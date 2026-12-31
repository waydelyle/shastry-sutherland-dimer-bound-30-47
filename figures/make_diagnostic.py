#!/usr/bin/env python3
"""
Reproducible generator for figures/diagnostic.png.
Reads witnesses/witness.json to confirm g = 30/47 and plots:
  (A) Certified dimer-phase ground-state energy density e_0(g) = -3/8 vs.
      Huber et al. (2024, Eqs. (17) and (24)) relaxed minimum upper bound
      -1/4 - g/4, with certified and numerical g_d benchmarks.
  (B) Exact 128-bit integer Cholesky-Gershgorin lower bounds (m_s / 2^48)
      across all 8 Z_2^3 sectors (48,619 nonvacuum S_z = 0 directions)
      certified by verification/audit_2_positivity.cpp.
"""

import sys

sys.dont_write_bytecode = True

import hashlib
import io
import os
import secrets
import shutil
import stat
import struct
import subprocess
import tempfile
import zlib
from fractions import Fraction
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_DEFAULT_ROOT = os.path.dirname(_SCRIPT_DIR)
_VERIFICATION_DIR = os.path.join(_REPO_DEFAULT_ROOT, "verification")
if _VERIFICATION_DIR not in sys.path:
    sys.path.insert(0, _VERIFICATION_DIR)

from release_io import (  # noqa: E402
    IMMUTABLE_RELEASE_SHA256,
    MAX_PNG_BYTES,
    collect_protected_inodes,
    normalize_alias_name,
    parse_strict_json_bytes,
    python_subproc_flags,
    read_regular_file_bytes,
    require,
    require_exact_int,
    resolve_safe_path,
    resolve_safe_path_with_ancestor,
    validate_png_structure,
    validate_witness_schema,
    verify_release_integrity,
)

# Exact __int128 Gershgorin margins from verification/audit_2_positivity.cpp (S = 2^24, S^2 = 2^48)
SECTOR_MARGINS = [
    ("+++", 6194, 136948362094643401226),
    ("++-", 6066, 2305554866358070705356),
    ("+-+", 6031, 106901065196648773275),
    ("+--", 6159, 122206089193769458418),
    ("-++", 5996, 69033812379399049046),
    ("-+-", 6123, 130105065328301984281),
    ("--+", 6089, 61469174667044623655),
    ("---", 5961, 6151910450950251527266),
]

CANONICAL_FIG_DIR_NAME = "figures"
CANONICAL_FIG_FILE_NAME = "diagnostic.png"
CANONICAL_FIG_REL = "figures/diagnostic.png"
CANONICAL_FIG_SHA256 = IMMUTABLE_RELEASE_SHA256[CANONICAL_FIG_REL]


def _validate_sector_margins():
    require(len(SECTOR_MARGINS) == 8, "Expected 8 Z_2^3 sectors")
    total_dim = 0
    for idx, item in enumerate(SECTOR_MARGINS):
        tag, dim, margin = item
        require(type(tag) is str and len(tag) == 3, f"Invalid sector tag at index {idx}")
        dim_int = require_exact_int(dim, f"SECTOR_MARGINS[{idx}].dim")
        margin_int = require_exact_int(margin, f"SECTOR_MARGINS[{idx}].margin")
        require(dim_int > 0, f"Non-positive sector dimension at index {idx}")
        require(margin_int > 0, f"Non-positive sector margin at index {idx}")
        total_dim += dim_int
    require(total_dim == 48619, f"Sector dimensions sum to {total_dim}, expected 48619")


def validate_png_bytes_full(png_bytes, *, max_bytes=MAX_PNG_BYTES):
    """
    Validate PNG bytes with BOTH pure-stdlib structural parser AND Pillow
    verify() + load() + palette index bounds.
    """
    info = validate_png_structure(png_bytes, max_bytes=max_bytes, check_indexed_pixels=True)

    # Pillow verify() pass
    try:
        with Image.open(io.BytesIO(png_bytes)) as im_v:
            im_v.verify()
    except Exception as exc:
        raise ValueError(f"Pillow verify() rejected PNG: {exc}") from exc

    # Pillow reopen + load() + palette bounds pass
    try:
        with Image.open(io.BytesIO(png_bytes)) as im_l:
            im_l.load()
            if im_l.size != (info["width"], info["height"]):
                raise ValueError("Pillow dimensions do not match PNG IHDR")
            if info["color_type"] == 3:
                require(im_l.mode == "P", f"Expected palette mode 'P', got {im_l.mode!r}")
                lo, hi = im_l.getextrema()
                require(
                    type(lo) is int and type(hi) is int and 0 <= lo and hi < info["palette_entries"],
                    f"Pillow palette indices [{lo}, {hi}] out of bounds for {info['palette_entries']} entries",
                )
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError(f"Pillow load() rejected PNG: {exc}") from exc

    return info


def _split_raw_file_path(raw_file):
    if type(raw_file) is not str or not raw_file:
        raise ValueError("Output file path must be a non-empty string")
    if raw_file.endswith("/"):
        raise ValueError(f"Output file path must not end with '/': {raw_file!r}")
    sep_idx = raw_file.rfind("/")
    if sep_idx == -1:
        raw_dir = "."
        leaf = raw_file
    elif sep_idx == 0:
        raw_dir = "/"
        leaf = raw_file[1:]
    else:
        raw_dir = raw_file[:sep_idx]
        leaf = raw_file[sep_idx + 1 :]
    if not leaf or leaf in (".", ".."):
        raise ValueError(f"Invalid output filename {leaf!r} in {raw_file!r}")
    if any(ord(ch) < 0x20 or ord(ch) == 0x7F or 0xD800 <= ord(ch) <= 0xDFFF for ch in leaf):
        raise ValueError(f"Forbidden character in output filename {leaf!r}")
    return raw_dir, leaf


def _repo_relative_components_if_contained(existing_ancestor, missing_parts, out_name, repo_root):
    """
    Walk ancestors of existing_ancestor with os.path.samefile against repo_root.
    If contained inside repo_root, returns tuple of repo-relative path components
    (including missing_parts and out_name). Otherwise returns None.
    """
    suffix = []
    cur = existing_ancestor
    while True:
        if os.path.samefile(str(cur), str(repo_root)):
            suffix.reverse()
            return tuple(suffix) + tuple(missing_parts) + (out_name,)
        parent = cur.parent
        if parent == cur:
            return None
        suffix.append(cur.name)
        cur = parent


class BoundOutputTarget:
    """
    Output target bound BEFORE preflight and BEFORE rendering via an open
    O_RDONLY | O_DIRECTORY | O_NOFOLLOW ancestor_fd and (st_dev, st_ino).
    """

    def __init__(
        self,
        ancestor_fd,
        ancestor_dev_ino,
        missing_parts,
        out_name,
        display_path,
        is_canonical_target,
        protected_inodes,
    ):
        self.ancestor_fd = ancestor_fd
        self.ancestor_dev_ino = ancestor_dev_ino
        self.missing_parts = missing_parts
        self.out_name = out_name
        self.display_path = display_path
        self.is_canonical_target = is_canonical_target
        self.protected_inodes = protected_inodes

    def close(self):
        if self.ancestor_fd is not None:
            os.close(self.ancestor_fd)
            self.ancestor_fd = None

    def publish_atomic(self, png_bytes):
        if self.ancestor_fd is None:
            raise ValueError("Output target descriptor is closed")
        cur_fd = self.ancestor_fd
        self.ancestor_fd = None
        dir_fd = None
        stage_name = None
        try:
            st = os.fstat(cur_fd)
            if not stat.S_ISDIR(st.st_mode) or (st.st_dev, st.st_ino) != self.ancestor_dev_ino:
                raise ValueError("Bound output ancestor directory identity changed")

            for part in self.missing_parts:
                try:
                    os.mkdir(part, 0o755, dir_fd=cur_fd)
                except FileExistsError:
                    pass
                try:
                    nxt_fd = os.open(part, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW, dir_fd=cur_fd)
                except OSError as exc:
                    raise ValueError(f"Failed to descend into output directory component {part!r}: {exc}") from exc
                os.close(cur_fd)
                cur_fd = nxt_fd

            dir_fd = cur_fd
            cur_fd = None

            # Re-verify destination entry inside dir_fd right before staging/replacing
            try:
                dst_st = os.lstat(self.out_name, dir_fd=dir_fd)
            except FileNotFoundError:
                dst_st = None
            if dst_st is not None:
                if stat.S_ISLNK(dst_st.st_mode) or not stat.S_ISREG(dst_st.st_mode):
                    raise ValueError(f"Destination {self.display_path} is not a regular file")
                if (dst_st.st_dev, dst_st.st_ino) in self.protected_inodes:
                    raise ValueError(f"Destination {self.display_path} is a hardlink to a protected file")

            # Stage exclusively via O_CREAT | O_EXCL | O_NOFOLLOW inside dir_fd
            stage_fd = None
            for _ in range(16):
                candidate = f".{self.out_name}.tmp.{os.getpid()}.{secrets.token_hex(8)}"
                try:
                    stage_fd = os.open(
                        candidate,
                        os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
                        0o644,
                        dir_fd=dir_fd,
                    )
                    stage_name = candidate
                    break
                except FileExistsError:
                    continue
            if stage_fd is None or stage_name is None:
                raise ValueError("Unable to create exclusive staging file in output directory")

            try:
                view = memoryview(png_bytes)
                written = 0
                total = len(png_bytes)
                while written < total:
                    n = os.write(stage_fd, view[written:])
                    if n <= 0:
                        raise ValueError("Short write to PNG staging file")
                    written += n
                os.fsync(stage_fd)
            finally:
                os.close(stage_fd)

            os.replace(stage_name, self.out_name, src_dir_fd=dir_fd, dst_dir_fd=dir_fd)
            stage_name = None
        finally:
            if stage_name is not None and dir_fd is not None:
                try:
                    os.unlink(stage_name, dir_fd=dir_fd)
                except OSError:
                    pass
            if dir_fd is not None:
                os.close(dir_fd)
            if cur_fd is not None:
                os.close(cur_fd)


def bind_output_target(
    repo_root,
    *,
    raw_output_dir=None,
    raw_output_file=None,
    is_canonical_witness=True,
):
    """
    Validate and bind output directory (or nearest existing ancestor) via
    O_RDONLY | O_DIRECTORY | O_NOFOLLOW + (st_dev, st_ino) BEFORE preflight
    and BEFORE rendering. Enforces repo containment, alias normalization,
    .git rejection, and protected inode checks.
    """
    if raw_output_dir is not None and raw_output_file is not None:
        raise ValueError("Specify at most one of --output-dir and --output")

    if raw_output_file is not None:
        raw_dir, out_name = _split_raw_file_path(raw_output_file)
    elif raw_output_dir is not None:
        raw_dir = raw_output_dir
        out_name = CANONICAL_FIG_FILE_NAME
    else:
        raw_dir = str(repo_root / CANONICAL_FIG_DIR_NAME)
        out_name = CANONICAL_FIG_FILE_NAME

    resolved_dir, existing_ancestor, missing_parts = resolve_safe_path_with_ancestor(raw_dir, expect_dir=True)
    # Also ensure out_name has no path separators or control chars
    if "/" in out_name or out_name in (".", "..") or not out_name:
        raise ValueError(f"Invalid output filename {out_name!r}")

    try:
        anc_lst = os.lstat(str(existing_ancestor))
    except OSError as exc:
        raise ValueError(f"Cannot lstat output ancestor {existing_ancestor}: {exc}") from exc
    if stat.S_ISLNK(anc_lst.st_mode) or not stat.S_ISDIR(anc_lst.st_mode):
        raise ValueError(f"Output ancestor is not a real directory: {existing_ancestor}")

    try:
        ancestor_fd = os.open(str(existing_ancestor), os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    except OSError as exc:
        raise ValueError(f"Cannot bind output directory {existing_ancestor}: {exc}") from exc

    try:
        anc_fst = os.fstat(ancestor_fd)
        if not stat.S_ISDIR(anc_fst.st_mode):
            raise ValueError("Bound output descriptor is not a directory")
        ancestor_dev_ino = (anc_fst.st_dev, anc_fst.st_ino)
        if ancestor_dev_ino != (anc_lst.st_dev, anc_lst.st_ino):
            raise ValueError("Output ancestor directory changed during open")

        rel_components = _repo_relative_components_if_contained(
            existing_ancestor, missing_parts, out_name, repo_root
        )
        is_canonical_target = False

        if rel_components is not None:
            norm_parts = tuple(normalize_alias_name(c) for c in rel_components)
            if not norm_parts:
                raise ValueError("Cannot write output directly over repository root")
            if norm_parts[0] == ".git":
                raise ValueError("Writing into .git is strictly forbidden")
            if norm_parts != (CANONICAL_FIG_DIR_NAME, CANONICAL_FIG_FILE_NAME):
                raise ValueError(
                    f"Non-canonical in-repo output path rejected: {'/'.join(rel_components)!r}"
                )
            if not is_canonical_witness:
                raise ValueError("Cannot overwrite canonical figure using non-canonical witness")

            # Normalize mixed-case or Unicode alias to exact canonical directory & filename
            is_canonical_target = True
            out_name = CANONICAL_FIG_FILE_NAME
            canonical_fig_dir = repo_root / CANONICAL_FIG_DIR_NAME
            try:
                canon_lst = os.lstat(str(canonical_fig_dir))
            except FileNotFoundError:
                canon_lst = None
            if canon_lst is not None:
                if stat.S_ISLNK(canon_lst.st_mode) or not stat.S_ISDIR(canon_lst.st_mode):
                    raise ValueError("Canonical figures directory is not a real directory")
                new_fd = os.open(str(canonical_fig_dir), os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
                os.close(ancestor_fd)
                ancestor_fd = new_fd
                new_fst = os.fstat(ancestor_fd)
                ancestor_dev_ino = (new_fst.st_dev, new_fst.st_ino)
                missing_parts = ()
                display_path = canonical_fig_dir / CANONICAL_FIG_FILE_NAME
            else:
                new_fd = os.open(str(repo_root), os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
                os.close(ancestor_fd)
                ancestor_fd = new_fd
                new_fst = os.fstat(ancestor_fd)
                ancestor_dev_ino = (new_fst.st_dev, new_fst.st_ino)
                missing_parts = (CANONICAL_FIG_DIR_NAME,)
                display_path = canonical_fig_dir / CANONICAL_FIG_FILE_NAME
        else:
            if not normalize_alias_name(out_name).endswith(".png"):
                raise ValueError(f"Output filename must end with .png: {out_name!r}")
            display_path = resolved_dir / out_name

        # Collect protected (st_dev, st_ino) for all non-canonical repo files and .git/
        protected_inodes = collect_protected_inodes(
            repo_root,
            exclude_rel_paths=(CANONICAL_FIG_REL,) if is_canonical_target else (),
        )

        # If target already exists inside bound existing directory, check it immediately
        if not missing_parts:
            try:
                dst_st = os.lstat(out_name, dir_fd=ancestor_fd)
            except FileNotFoundError:
                dst_st = None
            if dst_st is not None:
                if stat.S_ISLNK(dst_st.st_mode):
                    raise ValueError(f"Output target is a symlink: {display_path}")
                if stat.S_ISDIR(dst_st.st_mode):
                    raise ValueError(f"Output target is a directory: {display_path}")
                if not stat.S_ISREG(dst_st.st_mode):
                    raise ValueError(f"Output target is not a regular file: {display_path}")
                if (dst_st.st_dev, dst_st.st_ino) in protected_inodes:
                    raise ValueError(f"Output target is a hardlink to a protected file: {display_path}")

        return BoundOutputTarget(
            ancestor_fd=ancestor_fd,
            ancestor_dev_ino=ancestor_dev_ino,
            missing_parts=missing_parts,
            out_name=out_name,
            display_path=display_path,
            is_canonical_target=is_canonical_target,
            protected_inodes=protected_inodes,
        )
    except Exception:
        os.close(ancestor_fd)
        raise


def render_diagnostic_png_bytes(g_frac):
    """Render figures/diagnostic.png deterministically into in-memory PNG bytes."""
    g_val = float(g_frac)

    mpl.rcParams.update({
        "font.size": 9.5,
        "font.family": "DejaVu Sans",
        "text.color": "#13293d",
        "axes.labelcolor": "#13293d",
        "axes.titleweight": "bold",
        "axes.titlepad": 12,
        "axes.titlesize": 11.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#8ea2ad",
        "xtick.color": "#3d5361",
        "ytick.color": "#3d5361",
        "axes.unicode_minus": False,
    })

    navy = "#163c5c"
    teal = "#007a72"
    orange = "#b8541e"
    slate = "#5c707d"

    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(10.8, 4.8), gridspec_kw={"width_ratios": [1.38, 1.0]}
    )
    try:
        fig.subplots_adjust(left=0.092, right=0.968, top=0.765, bottom=0.22, wspace=0.34)

        fig.text(
            0.045,
            0.922,
            r"2D Spin-1/2 Shastry-Sutherland Dimer-Phase Bound: $g_d \geq 30/47$",
            weight="bold",
            size=14.8,
        )
        fig.text(
            0.046,
            0.864,
            r"Exact ground-state energy $e_0(g) = -3/8$ per site on all even $L \times L$ tori ($L \geq 4$) and thermodynamic limit",
            color="#476072",
            size=10.0,
        )

        # Panel A: Certified energy density and phase-boundary benchmarks
        ax.set_title("A  Certified Energy Density and Bounds", loc="left")
        x_cert = np.linspace(0.50, g_val, 200)
        x_ext = np.linspace(g_val, 0.70, 80)

        ax.fill_between(x_cert, -0.375, -0.25 - x_cert / 4.0, color="#e3f1ef", zorder=1)
        ax.plot(x_cert, -0.25 - x_cert / 4.0, lw=2.0, color=navy, ls="--", zorder=3)
        ax.plot(x_ext, -0.25 - x_ext / 4.0, lw=1.4, color=navy, ls="--", alpha=0.45, zorder=2)
        ax.plot(x_cert, np.full_like(x_cert, -0.375), lw=3.0, color=teal, zorder=4)
        ax.scatter([g_val], [-0.375], s=50, color=teal, zorder=6)

        # Vertical reference benchmarks
        ax.vlines(0.5914, -0.422, -0.375, color=slate, ls=":", lw=1.2, zorder=2)
        ax.vlines(0.6300, -0.422, -0.375, color=orange, ls=":", lw=1.5, zorder=3)
        ax.vlines(0.6750, -0.422, -0.368, color="#7d8f99", ls="-.", lw=1.1, zorder=2)
        ax.vlines(0.6970, -0.422, -0.368, color=navy, ls=":", lw=1.2, zorder=2)

        ax.text(0.503, -0.3718, r"Exact dimer energy $e_0 = -3/8$", color=teal, weight="bold", size=9.1)
        ax.annotate(
            "30/47 (~0.6383)",
            xy=(g_val, -0.375),
            xytext=(0.648, -0.3692),
            color=teal,
            weight="bold",
            size=8.6,
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="->", color=teal, lw=1.0, shrinkA=2, shrinkB=4),
        )

        # Proved separation arrow exactly at g = 30/47 (between -3/8 and -77/188)
        y_huber = -0.25 - g_val / 4.0
        ax.annotate(
            "",
            xy=(g_val, -0.3758),
            xytext=(g_val, y_huber + 0.0005),
            arrowprops=dict(arrowstyle="<->", color=navy, lw=1.25),
            zorder=5,
        )
        ax.text(
            0.642,
            0.5 * (-0.375 + y_huber),
            "Proved\ngap\n>= 13/376",
            ha="left",
            va="center",
            size=8.2,
            color=navy,
            weight="bold",
        )

        ax.text(
            0.503,
            -0.4135,
            "Huber et al. (2024) Eq. (24)\nfeasible upper bound: -1/4 - g/4",
            color=navy,
            size=8.4,
        )

        ax.text(0.5895, -0.4208, "LM01\n0.5914", color=slate, ha="right", va="bottom", size=7.8)
        ax.text(0.6280, -0.4208, "D20\n0.63", color=orange, ha="right", va="bottom", weight="bold", size=8.0)
        ax.text(0.6772, -0.394, r"$g_c \approx 0.675$", color="#5d707b", ha="left", va="center", rotation=90, size=7.9)
        ax.text(0.6992, -0.394, r"$g_d \leq 697/1000$", color=navy, ha="left", va="center", rotation=90, size=7.9)

        ax.set_xlim(0.496, 0.712)
        ax.set_ylim(-0.422, -0.365)
        ax.set_xticks([0.50, 0.55, 0.60, g_val, 0.675, 0.697])
        ax.set_xticklabels(["0.50", "0.55", "0.60", "30/47", "0.675", "0.697"], size=8.4)
        ax.set_xlabel(r"Square-lattice exchange coupling $g = J / J_D$", labelpad=7)
        ax.set_ylabel("Ground-state energy per site")
        ax.grid(axis="y", color="#e4eaee", lw=0.8)
        ax.set_axisbelow(True)

        # Panel B: Exact __int128 certified lower bounds lambda_min(A_s) >= m_s / 2^48
        bx.set_title("B  Exact 128-Bit Positivity Margins", loc="left")
        scale_sq = float(1 << 48)
        labels = [f"{tag} ({dim})" for tag, dim, _ in SECTOR_MARGINS]
        lmin_bounds = [m / scale_sq for _, _, m in SECTOR_MARGINS]
        min_val = min(lmin_bounds)
        colors = [orange if v == min_val else teal for v in lmin_bounds]

        y_pos = np.arange(len(SECTOR_MARGINS))
        bx.barh(y_pos, lmin_bounds, color=colors, height=0.58)
        bx.set_xscale("log")
        bx.set_xlim(1.0e4, 2.5e8)

        for i, v in enumerate(lmin_bounds):
            suffix = " (min)" if v == min_val else ""
            bx.text(
                v * 1.18,
                i,
                f"{v:.2e}{suffix}",
                va="center",
                size=8.2,
                color=orange if v == min_val else "#13293d",
                weight="bold" if v == min_val else "normal",
            )

        bx.set_yticks(y_pos, labels, family="DejaVu Sans Mono", size=8.4)
        bx.invert_yaxis()
        bx.set_xlabel(r"Certified $\lambda_{\min}(A_s) \geq m_s / 2^{48}$  (log scale)", labelpad=7)
        bx.grid(axis="x", which="major", color="#e4eaee", lw=0.8)
        bx.set_axisbelow(True)

        fig.text(
            0.046,
            0.038,
            "A: LM01 = Low & Muller-Hartmann (2001); D20 = OpenRSI-Physics D20 (63/100); upper bound 697/1000 from McBee (2026, Zenodo 25643697).\n"
            "B: Z_2^3 signs (R_X, R_Y, Z) and sector dimensions (48,619 nonvacuum S_z = 0 directions); all 8 sectors strictly positive definite in exact __int128.",
            size=8.1,
            color="#476072",
        )

        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=180, facecolor="white")
        buf.seek(0)
        with Image.open(buf) as raw_img:
            quant_img = raw_img.convert("RGB").quantize(
                colors=128,
                method=Image.Quantize.FASTOCTREE,
                dither=Image.Dither.NONE,
            )
        out_buf = io.BytesIO()
        quant_img.save(out_buf, format="PNG", optimize=True)
        return out_buf.getvalue()
    finally:
        plt.close(fig)


# -----------------------------------------------------------------------------
# Self-test suite (isolated temp dir, cleaned up, propagating -B and -O/-OO)
# -----------------------------------------------------------------------------
def _make_png_chunk(ctype, data):
    crc = zlib.crc32(data, zlib.crc32(ctype)) & 0xFFFFFFFF
    return struct.pack(">I", len(data)) + ctype + data + struct.pack(">I", crc)


def _expect_raises(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"Self-test expected ValueError for {label}, but call succeeded")


def run_selftest(repo_root):
    print("=== RUNNING FIGURE GENERATOR SELF-TEST ===")
    # 1. Validate canonical diagnostic.png in memory
    _, canonical_png, _ = read_regular_file_bytes(str(repo_root / CANONICAL_FIG_REL))
    validate_png_bytes_full(canonical_png)
    require(
        hashlib.sha256(canonical_png).hexdigest() == CANONICAL_FIG_SHA256,
        "Canonical diagnostic.png SHA-256 mismatch",
    )

    # 2. PNG structural negative controls
    ihdr_gray = _make_png_chunk(b"IHDR", struct.pack(">IIBBBBB", 1, 1, 8, 0, 0, 0, 0))
    idat_1px = _make_png_chunk(b"IDAT", zlib.compress(b"\x00\x7f"))
    iend = _make_png_chunk(b"IEND", b"")
    valid_gray_png = b"\x89PNG\r\n\x1a\n" + ihdr_gray + idat_1px + iend
    validate_png_bytes_full(valid_gray_png)

    # Bad magic
    _expect_raises(lambda: validate_png_structure(b"NOTAPNG!" + ihdr_gray + idat_1px + iend), "bad magic")
    # Bad CRC
    bad_crc_png = valid_gray_png[:-1] + bytes([valid_gray_png[-1] ^ 1])
    _expect_raises(lambda: validate_png_structure(bad_crc_png), "bad CRC32")
    # Unknown critical chunk
    unk_crit = _make_png_chunk(b"ABCD", b"")
    _expect_raises(lambda: validate_png_structure(b"\x89PNG\r\n\x1a\n" + ihdr_gray + unk_crit + idat_1px + iend), "unknown critical chunk")
    # PLTE on grayscale
    plte_1 = _make_png_chunk(b"PLTE", b"\x00\x00\x00")
    _expect_raises(lambda: validate_png_structure(b"\x89PNG\r\n\x1a\n" + ihdr_gray + plte_1 + idat_1px + iend), "PLTE on grayscale")
    # Oversized PLTE on 1-bit indexed (max 3 * 2^1 = 6 bytes; 9 bytes rejected)
    ihdr_idx1 = _make_png_chunk(b"IHDR", struct.pack(">IIBBBBB", 1, 1, 1, 3, 0, 0, 0))
    plte_3 = _make_png_chunk(b"PLTE", b"\x00" * 9)
    _expect_raises(lambda: validate_png_structure(b"\x89PNG\r\n\x1a\n" + ihdr_idx1 + plte_3 + idat_1px + iend), "PLTE > 3*2^bit_depth")
    # Non-contiguous IDAT
    anc = _make_png_chunk(b"tEXt", b"k\x00v")
    zdata = zlib.compress(b"\x00\x7f")
    _expect_raises(
        lambda: validate_png_structure(
            b"\x89PNG\r\n\x1a\n" + ihdr_gray + _make_png_chunk(b"IDAT", zdata[:2]) + anc + _make_png_chunk(b"IDAT", zdata[2:]) + iend
        ),
        "non-contiguous IDAT",
    )
    # Trailing bytes after IEND
    _expect_raises(lambda: validate_png_structure(valid_gray_png + b"\x00"), "trailing bytes after IEND")
    # Extra trailing data inside zlib stream
    idat_extra_zlib = _make_png_chunk(b"IDAT", zlib.compress(b"\x00\x7f") + b"junk")
    _expect_raises(lambda: validate_png_structure(b"\x89PNG\r\n\x1a\n" + ihdr_gray + idat_extra_zlib + iend), "zlib unused_data")
    # Invalid filter byte
    idat_bad_filter = _make_png_chunk(b"IDAT", zlib.compress(b"\x09\x7f"))
    _expect_raises(lambda: validate_png_structure(b"\x89PNG\r\n\x1a\n" + ihdr_gray + idat_bad_filter + iend), "invalid filter byte")
    # Palette index out of bounds
    ihdr_idx8 = _make_png_chunk(b"IHDR", struct.pack(">IIBBBBB", 1, 1, 8, 3, 0, 0, 0))
    idat_oob_idx = _make_png_chunk(b"IDAT", zlib.compress(b"\x00\x05"))
    _expect_raises(
        lambda: validate_png_bytes_full(b"\x89PNG\r\n\x1a\n" + ihdr_idx8 + plte_1 + idat_oob_idx + iend),
        "palette index out of bounds",
    )

    # 3. Isolated temp-dir output safety, canonical alias regeneration, and subprocess checks
    with tempfile.TemporaryDirectory(prefix="ss_fig_st_") as td:
        td_path = resolve_safe_path(td, expect_dir=True)
        repo_copy = td_path / "repo_copy"
        shutil.copytree(str(repo_root), str(repo_copy), symlinks=True)

        # (a) --check-only passes via subprocess propagating -B and -O/-OO
        base_cmd = [sys.executable, *python_subproc_flags(), str(repo_copy / "figures" / "make_diagnostic.py")]
        proc_chk = subprocess.run(base_cmd + ["--check-only"], capture_output=True, text=True, check=False)
        require(proc_chk.returncode == 0, f"--check-only failed: {proc_chk.stderr or proc_chk.stdout}")

        # (b) External --output-dir produces exact canonical bytes
        ext_out = td_path / "ext_out" / "nested"
        proc_ext = subprocess.run(base_cmd + ["--output-dir", str(ext_out)], capture_output=True, text=True, check=False)
        require(proc_ext.returncode == 0, f"--output-dir failed: {proc_ext.stderr or proc_ext.stdout}")
        gen_bytes = (ext_out / CANONICAL_FIG_FILE_NAME).read_bytes()
        require(hashlib.sha256(gen_bytes).hexdigest() == CANONICAL_FIG_SHA256, "External output SHA-256 mismatch")

        # (c) Reject non-canonical in-repo output, .git output, symlink output, FIFO output, hardlink to protected file
        _expect_raises(
            lambda: bind_output_target(repo_copy, raw_output_file=str(repo_copy / "figures" / "other.png")),
            "non-canonical in-repo file",
        )
        _expect_raises(
            lambda: bind_output_target(repo_copy, raw_output_dir=str(repo_copy / ".git")),
            ".git output dir",
        )
        sym_out = td_path / "sym_out"
        os.symlink(str(ext_out), str(sym_out))
        _expect_raises(
            lambda: bind_output_target(repo_copy, raw_output_dir=str(sym_out)),
            "symlink output dir",
        )
        fifo_dir = td_path / "fifo_dir"
        fifo_dir.mkdir()
        os.mkfifo(str(fifo_dir / CANONICAL_FIG_FILE_NAME))
        _expect_raises(
            lambda: bind_output_target(repo_copy, raw_output_dir=str(fifo_dir)),
            "FIFO target file",
        )
        hl_dir = td_path / "hl_dir"
        hl_dir.mkdir()
        os.link(str(repo_copy / "README.md"), str(hl_dir / CANONICAL_FIG_FILE_NAME))
        _expect_raises(
            lambda: bind_output_target(repo_copy, raw_output_dir=str(hl_dir)),
            "hardlink to protected README.md",
        )

        # (d) Canonical regeneration when canonical PNG was removed on disk via mixed-case alias
        canon_fig = repo_copy / CANONICAL_FIG_REL
        canon_fig.unlink()
        proc_regen = subprocess.run(
            base_cmd + ["--output", str(repo_copy / "figures" / "DIAGNOSTIC.PNG")],
            capture_output=True,
            text=True,
            check=False,
        )
        require(proc_regen.returncode == 0, f"Canonical alias regen failed: {proc_regen.stderr or proc_regen.stdout}")
        actual_names = os.listdir(str(repo_copy / "figures"))
        require(CANONICAL_FIG_FILE_NAME in actual_names, f"Expected canonical filename, got {actual_names}")
        require(
            hashlib.sha256(canon_fig.read_bytes()).hexdigest() == CANONICAL_FIG_SHA256,
            "Regenerated canonical figure SHA-256 mismatch",
        )

        # (e) Guarantee ZERO PNG writes on rejected input (e.g. tampered witness)
        bad_witness = td_path / "bad_witness.json"
        bad_witness.write_bytes(b'{"unit":10,"exchange":5,"blocks":[[[0],[[1,1,1]]]]}')
        sentinel_dir = td_path / "sentinel_out"
        proc_bad = subprocess.run(
            base_cmd + ["--witness", str(bad_witness), "--output-dir", str(sentinel_dir)],
            capture_output=True,
            text=True,
            check=False,
        )
        require(proc_bad.returncode != 0, "Tampered witness should fail")
        require(not sentinel_dir.exists(), "Rejected input must not create output directory or PNG")

    print("PASS: All figure generator self-tests passed!")


# -----------------------------------------------------------------------------
# CLI parser (preserves raw str arguments before Path construction)
# -----------------------------------------------------------------------------
def _parse_cli(argv):
    check_only = False
    selftest = False
    raw_output_dir = None
    raw_output_file = None
    raw_witness = None
    raw_repo_root = None

    i = 0
    n = len(argv)
    while i < n:
        arg = argv[i]
        if arg == "--check-only":
            check_only = True
            i += 1
        elif arg == "--selftest":
            selftest = True
            i += 1
        elif arg in ("-o", "--output-dir"):
            if i + 1 >= n:
                raise ValueError(f"{arg} requires a directory path")
            raw_output_dir = argv[i + 1]
            i += 2
        elif arg.startswith("--output-dir="):
            raw_output_dir = arg[len("--output-dir="):]
            i += 1
        elif arg == "--output":
            if i + 1 >= n:
                raise ValueError("--output requires a file path")
            raw_output_file = argv[i + 1]
            i += 2
        elif arg.startswith("--output="):
            raw_output_file = arg[len("--output="):]
            i += 1
        elif arg == "--witness":
            if i + 1 >= n:
                raise ValueError("--witness requires a file path")
            raw_witness = argv[i + 1]
            i += 2
        elif arg.startswith("--witness="):
            raw_witness = arg[len("--witness="):]
            i += 1
        elif arg == "--repo-root":
            if i + 1 >= n:
                raise ValueError("--repo-root requires a directory path")
            raw_repo_root = argv[i + 1]
            i += 2
        elif arg.startswith("--repo-root="):
            raw_repo_root = arg[len("--repo-root="):]
            i += 1
        else:
            raise ValueError(f"Unknown argument: {arg!r}")

    return check_only, selftest, raw_output_dir, raw_output_file, raw_witness, raw_repo_root


def main(argv=None):
    if argv is None:
        argv = sys.argv[1:]
    check_only, selftest, raw_output_dir, raw_output_file, raw_witness, raw_repo_root = _parse_cli(argv)

    if raw_repo_root is None:
        repo_root = resolve_safe_path(_REPO_DEFAULT_ROOT, expect_dir=True)
    else:
        repo_root = resolve_safe_path(raw_repo_root, expect_dir=True)

    if selftest:
        require(not check_only, "--selftest cannot be combined with --check-only")
        require(raw_output_dir is None and raw_output_file is None, "--selftest cannot be combined with output paths")
        run_selftest(repo_root)
        return

    canonical_witness = repo_root / "witnesses" / "witness.json"
    if raw_witness is None:
        raw_witness = str(canonical_witness)
    resolved_witness = resolve_safe_path(raw_witness, expect_dir=False)
    try:
        cw_st = os.lstat(str(canonical_witness))
    except OSError:
        cw_st = None
    is_canonical_witness = (
        cw_st is not None
        and not stat.S_ISLNK(cw_st.st_mode)
        and stat.S_ISREG(cw_st.st_mode)
        and os.path.samefile(str(resolved_witness), str(canonical_witness))
    )

    # Validate & bind output target BEFORE preflight and BEFORE rendering
    bound_target = None
    if not check_only or raw_output_dir is not None or raw_output_file is not None:
        bound_target = bind_output_target(
            repo_root,
            raw_output_dir=raw_output_dir,
            raw_output_file=raw_output_file,
            is_canonical_witness=is_canonical_witness,
        )

    try:
        # Preflight: single-read bytes_cache, witness schema & coupling, repo integrity
        _, witness_bytes, _ = read_regular_file_bytes(raw_witness)
        bytes_cache = {}
        if is_canonical_witness:
            bytes_cache["witnesses/witness.json"] = witness_bytes

        witness = parse_strict_json_bytes(
            witness_bytes,
            str(resolved_witness),
            require_trailing_lf=False,
            allow_floats=False,
        )
        u, e, _ = validate_witness_schema(witness, label=str(resolved_witness))
        g_frac = Fraction(e, u)
        require(g_frac == Fraction(30, 47), f"Unexpected g = {g_frac}")
        _validate_sector_margins()

        allow_missing_fig = (not check_only) and (bound_target is not None) and bound_target.is_canonical_target
        if is_canonical_witness:
            verify_release_integrity(
                repo_root,
                bytes_cache=bytes_cache,
                allow_missing_canonical_figure=allow_missing_fig,
                validate_png=True,
            )

        if check_only:
            if is_canonical_witness:
                require(
                    CANONICAL_FIG_REL in bytes_cache,
                    "Canonical figures/diagnostic.png is missing during --check-only",
                )
                png_info = validate_png_bytes_full(bytes_cache[CANONICAL_FIG_REL])
                actual_sha = hashlib.sha256(bytes_cache[CANONICAL_FIG_REL]).hexdigest()
                require(
                    actual_sha == CANONICAL_FIG_SHA256,
                    f"Canonical diagnostic.png SHA-256 mismatch: {actual_sha}",
                )
                print(
                    f"CHECK-ONLY PASS: {repo_root / CANONICAL_FIG_REL} "
                    f"({len(bytes_cache[CANONICAL_FIG_REL])} bytes, "
                    f"{png_info['width']}x{png_info['height']}, sha256={actual_sha})"
                )
            else:
                png_bytes = render_diagnostic_png_bytes(g_frac)
                png_info = validate_png_bytes_full(png_bytes, max_bytes=MAX_PNG_BYTES)
                print(
                    f"CHECK-ONLY PASS (external witness): rendered valid PNG in memory "
                    f"({len(png_bytes)} bytes, {png_info['width']}x{png_info['height']})"
                )
            return

        # Render deterministically in memory and validate BEFORE touching disk
        png_bytes = render_diagnostic_png_bytes(g_frac)
        png_info = validate_png_bytes_full(png_bytes, max_bytes=MAX_PNG_BYTES)
        rendered_sha = hashlib.sha256(png_bytes).hexdigest()
        if is_canonical_witness:
            require(
                rendered_sha == CANONICAL_FIG_SHA256,
                f"Rendered diagnostic.png SHA-256 {rendered_sha} != pinned {CANONICAL_FIG_SHA256}",
            )

        # Atomic dir_fd-relative publish
        bound_target.publish_atomic(png_bytes)
        print(
            f"Wrote {bound_target.display_path} ({len(png_bytes)} bytes, "
            f"{png_info['width']}x{png_info['height']}, sha256={rendered_sha})"
        )
    finally:
        if bound_target is not None:
            bound_target.close()


if __name__ == "__main__":
    main()
