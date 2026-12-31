"""
Strict stdlib-only I/O, path safety, JSON parsing, metadata schema,
repository inventory, PNG structural validation, and release integrity
helpers for the Shastry-Sutherland dimer-phase verification suite.
"""

import hashlib
import json
import math
import os
import re
import stat
import struct
import sys
import unicodedata
import zlib
from pathlib import Path

# -----------------------------------------------------------------------------
# Release manifest constants
# -----------------------------------------------------------------------------
IMMUTABLE_RELEASE_SHA256 = {
    ".gitignore": "8164fcb5b1b1ff799709016d8cb5990da74c810946d3c296f165acf021bf326e",
    "LICENSE": "87139eeaa93ec7b45b301588027b7eac36bbdf2a43389ce15e93724649624c5b",
    "README.md": "6815ce05e424068dea2dd65455d8bc9b05004eb17524c3b689cbedee2d563a3e",
    "data/dead_end_ledger.csv": "2fe7ec6c5c2cf9859b96ee7198abbc22568849dccb4cd9d6422215d4c8719b9f",
    "figures/diagnostic.png": "27e65c7bd60a75ab8c42566311e64c2a318633528f84b72a380428531763cc11",
    "paper/proof.md": "1bdbf4c70bc04eb310279c1fb96d6138fcfe8266e557f1c9e5ad2c94fd3ef8ba",
    "paper/sources.md": "ab02d8ad22448686f3008baeda0d8f84a68e34824cad090940349ad170d71f14",
    "paper/summary.md": "9081469b4b8494c1aadceeb6b6a900e470af1b5176ae93abb9fa7bed788d1ed5",
    "verification/audit_2_positivity.cpp": "c3a21e36fb1378b3849a7bd332475f2473d2c9d478d1178e6aefbcbef951102e",
    "verification/audit_3_torus16.cpp": "c7e7bfe275772f373a1cdc59d341003077826aba26194c495486dffad0f82116",
    "witnesses/witness.json": "184483bf811bec0b20402a094bbc8bdcbbf65acbec99c0332c59020d4dbd9469",
}

MUTABLE_RELEASE_FILES = frozenset({
    ".zenodo.json",
    "figures/make_diagnostic.py",
    "verification/audit_1_tiling_su2_huber.py",
    "verification/release_io.py",
})

EXPECTED_SHA256SUMS_FILES = frozenset(IMMUTABLE_RELEASE_SHA256) | MUTABLE_RELEASE_FILES
EXPECTED_REPO_FILES = EXPECTED_SHA256SUMS_FILES | {"SHA256SUMS"}
EXPECTED_REPO_DIRS = frozenset({"data", "figures", "paper", "verification", "witnesses"})

EXPECTED_CREATOR_NAME = "Lyle, Wayde"
EXPECTED_CREATOR_ORCID = "0009-0002-3379-4540"

MAX_FILE_BYTES = 100 * 1024 * 1024
MAX_PNG_BYTES = 150_000
MAX_PNG_DIM = 16384
MAX_PNG_DECOMPRESSED_BYTES = 64 * 1024 * 1024
MAX_JSON_DEPTH = 64

FORBIDDEN_TEXT_CHARS = frozenset({
    "\x00",
    "\r",
    "\x0b",
    "\x0c",
    "\x1c",
    "\x1d",
    "\x1e",
    "\x85",
    "\u2028",
    "\u2029",
})

_ORCID_RE = re.compile(r"^[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]$", re.ASCII)
_SHA256SUMS_LINE_RE = re.compile(r"^([0-9a-f]{64})  ([^\x00-\x1f\x7f]+)$", re.ASCII)
_GIT_SHA1_RE = re.compile(r"^[0-9a-f]{40}$", re.ASCII)
_GIT_OBJ_FANOUT_RE = re.compile(r"^[0-9a-f]{2}$", re.ASCII)
_GIT_OBJ_NAME_RE = re.compile(r"^[0-9a-f]{38}$", re.ASCII)
_GIT_PACK_FILE_RE = re.compile(
    r"^(pack-[0-9a-f]{40}\.(pack|idx|rev|bitmap|mtimes)|multi-pack-index)$",
    re.ASCII,
)
_GIT_COMMIT_GRAPH_FILE_RE = re.compile(
    r"^(commit-graph-chain|graph-[0-9a-f]{40}\.graph)$",
    re.ASCII,
)

ALLOWED_GIT_TOP_FILES = frozenset({
    "HEAD",
    "config",
    "description",
    "index",
    "packed-refs",
    "COMMIT_EDITMSG",
    "FETCH_HEAD",
    "ORIG_HEAD",
    "shallow",
})
ALLOWED_GIT_TOP_DIRS = frozenset({
    "branches",
    "hooks",
    "info",
    "logs",
    "objects",
    "refs",
})
ALLOWED_GIT_OBJECTS_INFO_FILES = frozenset({
    "packs",
    "alternates",
    "http-alternates",
    "commit-graph",
})
ALLOWED_GIT_INFO_FILES = frozenset({
    "exclude",
    "refs",
    "attributes",
    "sparse-checkout",
})

_MACOS_LEADING_OS_SYMLINKS = {
    "tmp": ("private/tmp", "/private/tmp"),
    "var": ("private/var", "/private/var"),
    "etc": ("private/etc", "/private/etc"),
}

_PNG_MAGIC = b"\x89PNG\r\n\x1a\n"
_PNG_VALID_COLOR_DEPTHS = {
    0: (1, 2, 4, 8, 16),
    2: (8, 16),
    3: (1, 2, 4, 8),
    4: (8, 16),
    6: (8, 16),
}
_PNG_CHANNELS = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}
_ADAM7_PASSES = (
    (0, 0, 8, 8),
    (4, 0, 8, 8),
    (0, 4, 4, 8),
    (2, 0, 4, 4),
    (0, 2, 2, 4),
    (1, 0, 2, 2),
    (0, 1, 1, 2),
)


# -----------------------------------------------------------------------------
# Always-on assertions, type checks, and subprocess flags
# -----------------------------------------------------------------------------
def require(cond, msg):
    """Always-on invariant check (active under -O and -OO)."""
    if not cond:
        raise ValueError(msg)


def require_exact_int(val, label):
    """Require exact Python int, strictly rejecting bool and other subclasses."""
    if type(val) is not int:
        raise ValueError(f"{label} must be an exact int, got {type(val).__name__}")
    return val


def python_subproc_flags():
    """Return Python flags propagating -B and -O / -OO without using __debug__."""
    flags = ["-B"]
    opt = sys.flags.optimize
    if opt == 1:
        flags.append("-O")
    elif opt >= 2:
        flags.append("-OO")
    return flags


# -----------------------------------------------------------------------------
# Raw-component POSIX path resolution
# -----------------------------------------------------------------------------
def _check_string_no_surrogates_or_controls(text, label, *, allow_lf=True):
    if type(text) is not str:
        raise ValueError(f"{label} must be str, got {type(text).__name__}")
    for ch in text:
        code = ord(ch)
        if 0xD800 <= code <= 0xDFFF:
            raise ValueError(f"{label} contains unpaired UTF-16 surrogate U+{code:04X}")
        if ch in FORBIDDEN_TEXT_CHARS:
            raise ValueError(f"{label} contains forbidden character U+{code:04X}")
        if not allow_lf and ch == "\n":
            raise ValueError(f"{label} contains forbidden newline")


def _lstat_or_none(path_str):
    try:
        return os.lstat(path_str)
    except FileNotFoundError:
        return None


def _require_real_dir(path_str, raw_label):
    try:
        st = os.lstat(path_str)
    except OSError as exc:
        raise ValueError(f"Directory does not exist or cannot be stated for {raw_label!r}") from exc
    if stat.S_ISLNK(st.st_mode):
        raise ValueError(f"Symlink component rejected in path {raw_label!r}")
    if not stat.S_ISDIR(st.st_mode):
        raise ValueError(f"Non-directory component traversed in path {raw_label!r}")
    return st


def _maybe_resolve_macos_leading_symlink(cur, comp):
    if sys.platform != "darwin" or cur != "/" or comp not in _MACOS_LEADING_OS_SYMLINKS:
        return None
    candidate = "/" + comp
    st = _lstat_or_none(candidate)
    if st is None or not stat.S_ISLNK(st.st_mode):
        return None
    target = os.readlink(candidate)
    if target not in _MACOS_LEADING_OS_SYMLINKS[comp]:
        return None
    priv_st = _lstat_or_none("/private")
    if priv_st is None or stat.S_ISLNK(priv_st.st_mode) or not stat.S_ISDIR(priv_st.st_mode):
        return None
    dest = "/private/" + comp
    dest_st = _lstat_or_none(dest)
    if dest_st is None or stat.S_ISLNK(dest_st.st_mode) or not stat.S_ISDIR(dest_st.st_mode):
        return None
    return dest


def resolve_safe_path(
    raw_path,
    *,
    expect_dir=None,
    allow_missing_leaf=False,
    allow_missing_ancestors=False,
    base_dir=None,
):
    """
    Walk original raw POSIX components BEFORE any lexical collapsing.
    Preserves trailing '/' and '/.' on regular files so they are rejected.
    Rejects symlinks on every component (allowing only macOS /tmp, /var, /etc
    leading OS symlinks) and enforces S_ISDIR before every '.', '..', trailing '/',
    or descent step.
    """
    if type(raw_path) is not str:
        raise ValueError(f"Path must be raw str, got {type(raw_path).__name__}")
    _check_string_no_surrogates_or_controls(raw_path, "path", allow_lf=False)
    if raw_path == "":
        raise ValueError("Empty path is not allowed")

    has_trailing_slash = raw_path.endswith("/")
    if has_trailing_slash and expect_dir is False:
        raise ValueError(f"Trailing slash forbidden for file path {raw_path!r}")

    is_abs = raw_path.startswith("/")
    if is_abs:
        cur = "/"
        _require_real_dir("/", raw_path)
        rest = raw_path[1:]
        parts = [] if rest == "" else rest.split("/")
    else:
        if base_dir is None:
            cwd = os.getcwd()
            cur = str(resolve_safe_path(cwd, expect_dir=True))
        else:
            cur = str(resolve_safe_path(base_dir, expect_dir=True))
        parts = raw_path.split("/")

    missing_started = False
    missing_count = 0
    seen_nonempty = 0
    total_parts = len(parts)

    for idx, comp in enumerate(parts):
        is_last = idx == total_parts - 1
        if comp == "":
            if missing_started:
                if is_last and expect_dir is not False:
                    continue
                raise ValueError(f"Empty path segment after missing component in {raw_path!r}")
            _require_real_dir(cur, raw_path)
            continue

        if comp == ".":
            if missing_started:
                raise ValueError(f"Dot component after missing path in {raw_path!r}")
            _require_real_dir(cur, raw_path)
            continue

        if comp == "..":
            if missing_started:
                raise ValueError(f"Parent traversal after missing path in {raw_path!r}")
            _require_real_dir(cur, raw_path)
            if cur != "/":
                cur = os.path.dirname(cur) or "/"
            _require_real_dir(cur, raw_path)
            continue

        seen_nonempty += 1
        if missing_started:
            if not allow_missing_ancestors:
                raise ValueError(f"Missing intermediate directory in path {raw_path!r}")
            cur = os.path.join(cur, comp)
            missing_count += 1
            continue

        _require_real_dir(cur, raw_path)

        if is_abs and seen_nonempty == 1 and cur == "/":
            macos_dest = _maybe_resolve_macos_leading_symlink(cur, comp)
            if macos_dest is not None:
                cur = macos_dest
                continue

        nxt = "/" + comp if cur == "/" else cur + "/" + comp
        st = _lstat_or_none(nxt)
        if st is None:
            if allow_missing_leaf and (is_last or (idx == total_parts - 2 and parts[total_parts - 1] == "" and expect_dir is not False)):
                cur = nxt
                missing_started = True
                missing_count += 1
                continue
            if allow_missing_ancestors and expect_dir is not False:
                cur = nxt
                missing_started = True
                missing_count += 1
                continue
            raise ValueError(f"Path component does not exist: {raw_path!r}")

        if stat.S_ISLNK(st.st_mode):
            raise ValueError(f"Symlink component rejected in path {raw_path!r}")

        if not is_last:
            if not stat.S_ISDIR(st.st_mode):
                raise ValueError(f"Non-directory component traversed in path {raw_path!r}")

        cur = nxt

    if not missing_started:
        st = _lstat_or_none(cur)
        if st is None:
            raise ValueError(f"Resolved path does not exist: {raw_path!r}")
        if stat.S_ISLNK(st.st_mode):
            raise ValueError(f"Resolved path is a symlink: {raw_path!r}")
        if has_trailing_slash and not stat.S_ISDIR(st.st_mode):
            raise ValueError(f"Trailing slash requires directory: {raw_path!r}")
        if expect_dir is True and not stat.S_ISDIR(st.st_mode):
            raise ValueError(f"Expected directory, got non-directory: {raw_path!r}")
        if expect_dir is False and not stat.S_ISREG(st.st_mode):
            raise ValueError(f"Expected regular file, got non-regular file: {raw_path!r}")

    return Path(cur)


def resolve_safe_path_with_ancestor(raw_path, *, expect_dir=True):
    """
    Resolve raw_path safely (allowing missing trailing directory components),
    returning (resolved_path, deepest_existing_ancestor_path, missing_parts_tuple).
    """
    resolved = resolve_safe_path(
        raw_path,
        expect_dir=expect_dir,
        allow_missing_leaf=True,
        allow_missing_ancestors=True,
    )
    parts_missing = []
    cur = resolved
    while _lstat_or_none(str(cur)) is None:
        parent = cur.parent
        if parent == cur:
            raise ValueError(f"No existing ancestor for {raw_path!r}")
        parts_missing.append(cur.name)
        cur = parent
    st = _lstat_or_none(str(cur))
    if st is None or stat.S_ISLNK(st.st_mode) or not stat.S_ISDIR(st.st_mode):
        raise ValueError(f"Nearest existing ancestor is not a real directory for {raw_path!r}")
    parts_missing.reverse()
    return resolved, cur, tuple(parts_missing)


# -----------------------------------------------------------------------------
# Non-blocking strict raw-byte file I/O & UTF-8 LF-only decoding
# -----------------------------------------------------------------------------
def read_regular_file_bytes(raw_path, *, max_bytes=MAX_FILE_BYTES, base_dir=None):
    """
    Resolve raw_path safely, pre-check lstat (not S_ISLNK and S_ISREG),
    open with O_RDONLY | O_NOFOLLOW | O_NONBLOCK, verify fstat S_ISREG and
    (st_dev, st_ino) identity, and read raw bytes without ever blocking on FIFOs.
    """
    resolved = resolve_safe_path(raw_path, expect_dir=False, base_dir=base_dir)
    path_str = str(resolved)
    try:
        lst = os.lstat(path_str)
    except OSError as exc:
        raise ValueError(f"Cannot lstat {raw_path!r}: {exc}") from exc
    if stat.S_ISLNK(lst.st_mode) or not stat.S_ISREG(lst.st_mode):
        raise ValueError(f"Not a regular file: {raw_path!r}")

    flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK
    try:
        fd = os.open(path_str, flags)
    except OSError as exc:
        raise ValueError(f"Cannot open regular file {raw_path!r}: {exc}") from exc
    try:
        fst = os.fstat(fd)
        if not stat.S_ISREG(fst.st_mode):
            raise ValueError(f"Opened descriptor is not a regular file: {raw_path!r}")
        if (fst.st_dev, fst.st_ino) != (lst.st_dev, lst.st_ino):
            raise ValueError(f"File identity changed during open: {raw_path!r}")
        if fst.st_size > max_bytes:
            raise ValueError(f"File exceeds size limit ({fst.st_size} > {max_bytes}): {raw_path!r}")
        chunks = []
        total = 0
        while True:
            chunk = os.read(fd, 65536)
            if not chunk:
                break
            total += len(chunk)
            if total > max_bytes:
                raise ValueError(f"File exceeded size limit while reading: {raw_path!r}")
            chunks.append(chunk)
        data = b"".join(chunks)
    finally:
        os.close(fd)
    return resolved, data, fst


def decode_strict_utf8_text(raw, label, *, require_trailing_lf=True):
    """
    Decode raw bytes as strict UTF-8 rejecting BOM, NUL, CR, exotic Unicode
    line breaks, unpaired UTF-16 surrogates, and (optionally) missing trailing LF.
    """
    if type(raw) is not bytes:
        raise ValueError(f"{label}: expected bytes, got {type(raw).__name__}")
    if raw.startswith(b"\xef\xbb\xbf") or raw.startswith(b"\xff\xfe") or raw.startswith(b"\xfe\xff"):
        raise ValueError(f"{label}: byte order mark (BOM) is forbidden")
    if raw.startswith(b"\x00\x00\xfe\xff") or raw.startswith(b"\xff\xfe\x00\x00"):
        raise ValueError(f"{label}: UTF-32 byte order mark (BOM) is forbidden")
    if b"\x00" in raw:
        raise ValueError(f"{label}: NUL byte is forbidden")
    if b"\r" in raw:
        raise ValueError(f"{label}: CR (0x0D) is forbidden")
    try:
        text = raw.decode("utf-8", errors="strict")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label}: invalid UTF-8 encoding") from exc
    _check_string_no_surrogates_or_controls(text, label, allow_lf=True)
    if require_trailing_lf:
        if not text or not text.endswith("\n"):
            raise ValueError(f"{label}: missing required trailing LF")
    return text


# -----------------------------------------------------------------------------
# Single hooked strict JSON parser & serializer
# -----------------------------------------------------------------------------
def _validate_json_tree(root_obj, label):
    stack = [(root_obj, 0)]
    while stack:
        obj, depth = stack.pop()
        if depth > MAX_JSON_DEPTH:
            raise ValueError(f"{label}: JSON nesting depth exceeds {MAX_JSON_DEPTH}")
        if type(obj) is str:
            _check_string_no_surrogates_or_controls(obj, f"{label} string", allow_lf=True)
        elif type(obj) is dict:
            for k, v in obj.items():
                _check_string_no_surrogates_or_controls(k, f"{label} key", allow_lf=True)
                stack.append((v, depth + 1))
        elif type(obj) is list:
            for item in obj:
                stack.append((item, depth + 1))
        elif obj is None or type(obj) in (bool, int, float):
            continue
        else:
            raise ValueError(f"{label}: unexpected JSON value type {type(obj).__name__}")


def parse_strict_json_bytes(raw, label, *, require_trailing_lf=True, allow_floats=False):
    """
    Single strict JSON parser with parse_constant, parse_float (rejecting
    overflow, underflow, and -0.0), parse_int (rejecting -0), object_pairs_hook
    (rejecting duplicate keys), and iterative post-parse tree validation.
    """
    text = decode_strict_utf8_text(raw, label, require_trailing_lf=require_trailing_lf)

    def _reject_constant(token):
        raise ValueError(f"{label}: forbidden JSON constant {token!r}")

    def _strict_parse_int(token):
        if token == "-0" or token.startswith("-0"):
            raise ValueError(f"{label}: negative zero integer {token!r} is forbidden")
        return int(token)

    def _strict_parse_float(token):
        val = float(token)
        if not math.isfinite(val):
            raise ValueError(f"{label}: floating-point overflow in {token!r}")
        if val == 0.0:
            if math.copysign(1.0, val) < 0.0 or token.startswith("-"):
                raise ValueError(f"{label}: negative zero float {token!r} is forbidden")
            mantissa = token.split("e")[0].split("E")[0]
            if any(ch in "123456789" for ch in mantissa):
                raise ValueError(f"{label}: floating-point underflow to zero in {token!r}")
        if not allow_floats:
            raise ValueError(f"{label}: floating-point literal {token!r} is not permitted")
        return val

    def _unique_object_pairs(pairs):
        out = {}
        for key, val in pairs:
            _check_string_no_surrogates_or_controls(key, f"{label} key", allow_lf=True)
            if key in out:
                raise ValueError(f"{label}: duplicate JSON key {key!r}")
            out[key] = val
        return out

    try:
        parsed = json.loads(
            text,
            parse_constant=_reject_constant,
            parse_float=_strict_parse_float,
            parse_int=_strict_parse_int,
            object_pairs_hook=_unique_object_pairs,
        )
    except json.JSONDecodeError as exc:
        raise ValueError(f"{label}: JSON syntax error: {exc.msg}") from exc

    _validate_json_tree(parsed, label)
    return parsed


def dumps_strict_json(obj, **kwargs):
    """JSON serializer with allow_nan=False enforced."""
    kwargs["allow_nan"] = False
    return json.dumps(obj, **kwargs)


# -----------------------------------------------------------------------------
# ORCID ISO 7064 MOD 11-2 & closed-schema .zenodo.json validation
# -----------------------------------------------------------------------------
def validate_orcid(orcid, label="orcid"):
    """Validate ASCII ORCID format and ISO/IEC 7064 MOD 11-2 checksum."""
    if type(orcid) is not str:
        raise ValueError(f"{label} must be str")
    if not _ORCID_RE.match(orcid):
        raise ValueError(f"{label} has invalid ASCII format: {orcid!r}")
    digits = orcid.replace("-", "")
    total = 0
    for ch in digits[:15]:
        total = (total + (ord(ch) - 48)) * 2
    remainder = total % 11
    result = (12 - remainder) % 11
    expected_check = "X" if result == 10 else chr(48 + result)
    if digits[15] != expected_check:
        raise ValueError(f"{label} failed ISO 7064 MOD 11-2 checksum: {orcid!r}")
    return orcid


def validate_zenodo_metadata_bytes(raw):
    """Validate .zenodo.json against its strict closed schema and creator ORCID."""
    data = parse_strict_json_bytes(
        raw,
        ".zenodo.json",
        require_trailing_lf=True,
        allow_floats=False,
    )
    if type(data) is not dict:
        raise ValueError(".zenodo.json root must be a JSON object")

    expected_keys = {"title", "upload_type", "license", "creators", "description", "keywords"}
    actual_keys = set(data.keys())
    if actual_keys != expected_keys:
        missing = sorted(expected_keys - actual_keys)
        extra = sorted(actual_keys - expected_keys)
        raise ValueError(f".zenodo.json schema mismatch: missing={missing}, extra={extra}")

    for field in ("title", "upload_type", "license", "description"):
        val = data[field]
        if type(val) is not str or not val or val != val.strip():
            raise ValueError(f".zenodo.json field {field!r} must be a non-empty trimmed string")
        if "\u2014" in val or "\u2013" in val:
            raise ValueError(f".zenodo.json field {field!r} contains forbidden dash")

    require(data["upload_type"] == "dataset", ".zenodo.json upload_type must be 'dataset'")
    require(data["license"] == "MIT", ".zenodo.json license must be 'MIT'")

    creators = data["creators"]
    if type(creators) is not list or len(creators) == 0:
        raise ValueError(".zenodo.json creators must be a non-empty list")

    expected_creator_keys = {"name", "affiliation", "orcid"}
    found_primary = False
    for idx, creator in enumerate(creators):
        if type(creator) is not dict:
            raise ValueError(f".zenodo.json creators[{idx}] must be an object")
        if set(creator.keys()) != expected_creator_keys:
            raise ValueError(f".zenodo.json creators[{idx}] must have exact keys {sorted(expected_creator_keys)}")
        for cfield in ("name", "affiliation", "orcid"):
            cval = creator[cfield]
            if type(cval) is not str or not cval or cval != cval.strip():
                raise ValueError(f".zenodo.json creators[{idx}].{cfield} must be a non-empty trimmed string")
        validate_orcid(creator["orcid"], label=f".zenodo.json creators[{idx}].orcid")
        if creator["name"] == EXPECTED_CREATOR_NAME and creator["orcid"] == EXPECTED_CREATOR_ORCID:
            found_primary = True
    require(found_primary, f".zenodo.json missing expected creator {EXPECTED_CREATOR_NAME} ({EXPECTED_CREATOR_ORCID})")

    keywords = data["keywords"]
    if type(keywords) is not list or len(keywords) == 0:
        raise ValueError(".zenodo.json keywords must be a non-empty list")
    seen_kw = set()
    for idx, kw in enumerate(keywords):
        if type(kw) is not str or not kw or kw != kw.strip():
            raise ValueError(f".zenodo.json keywords[{idx}] must be a non-empty trimmed string")
        if kw in seen_kw:
            raise ValueError(f".zenodo.json duplicate keyword {kw!r}")
        seen_kw.add(kw)

    return data


# -----------------------------------------------------------------------------
# Witness JSON strict schema validation
# -----------------------------------------------------------------------------
def validate_witness_schema(witness, label="witness.json"):
    """Validate closed schema and exact int types for witness JSON."""
    if type(witness) is not dict:
        raise ValueError(f"{label}: root must be a JSON object")
    expected_keys = {"unit", "exchange", "blocks"}
    if set(witness.keys()) != expected_keys:
        raise ValueError(f"{label}: expected exact keys {sorted(expected_keys)}, got {sorted(witness.keys())}")
    u = require_exact_int(witness["unit"], f"{label}.unit")
    e = require_exact_int(witness["exchange"], f"{label}.exchange")
    require(u > 0, f"{label}.unit must be positive")
    require(e > 0, f"{label}.exchange must be positive")

    blocks = witness["blocks"]
    if type(blocks) is not list or len(blocks) == 0:
        raise ValueError(f"{label}.blocks must be a non-empty list")

    seen_supps = set()
    for b_idx, block in enumerate(blocks):
        if type(block) is not list or len(block) != 2:
            raise ValueError(f"{label}.blocks[{b_idx}] must be a [supp, entries] pair")
        supp, entries = block
        if type(supp) is not list or len(supp) not in (1, 2, 3):
            raise ValueError(f"{label}.blocks[{b_idx}].supp must be a list of length 1..3")
        prev = -1
        for s_idx, s in enumerate(supp):
            s_val = require_exact_int(s, f"{label}.blocks[{b_idx}].supp[{s_idx}]")
            if not (0 <= s_val <= 8):
                raise ValueError(f"{label}.blocks[{b_idx}].supp[{s_idx}] out of range 0..8")
            if s_val <= prev:
                raise ValueError(f"{label}.blocks[{b_idx}].supp must be strictly increasing")
            prev = s_val
        supp_key = tuple(supp)
        if supp_key in seen_supps:
            raise ValueError(f"{label}: duplicate block support {supp_key}")
        seen_supps.add(supp_key)

        dim = 4 ** len(supp)
        if type(entries) is not list:
            raise ValueError(f"{label}.blocks[{b_idx}].entries must be a list")
        seen_rc = set()
        for e_idx, entry in enumerate(entries):
            if type(entry) is not list or len(entry) != 3:
                raise ValueError(f"{label}.blocks[{b_idx}].entries[{e_idx}] must be [r, c, v]")
            r = require_exact_int(entry[0], f"{label}.blocks[{b_idx}].entries[{e_idx}][0]")
            c = require_exact_int(entry[1], f"{label}.blocks[{b_idx}].entries[{e_idx}][1]")
            require_exact_int(entry[2], f"{label}.blocks[{b_idx}].entries[{e_idx}][2]")
            if not (0 <= r < dim and 0 <= c < dim):
                raise ValueError(f"{label}.blocks[{b_idx}].entries[{e_idx}] index out of bounds")
            if (r, c) in seen_rc:
                raise ValueError(f"{label}.blocks[{b_idx}] duplicate matrix index ({r}, {c})")
            seen_rc.add((r, c))
    return u, e, blocks


# -----------------------------------------------------------------------------
# Strict .git validation & recursive repository inventory scan
# -----------------------------------------------------------------------------
def _raise_walk_error(err):
    raise ValueError(f"Unreadable directory entry during walk: {err}") from err


def validate_git_ref_name(ref_name):
    """Validate a git ref name (refs/...) against git-check-ref-format rules."""
    if type(ref_name) is not str or not ref_name:
        raise ValueError("Git ref name must be a non-empty string")
    if not ref_name.startswith("refs/"):
        raise ValueError(f"Git ref name must start with 'refs/': {ref_name!r}")
    if ref_name.endswith("/") or ref_name.endswith("."):
        raise ValueError(f"Git ref name has forbidden trailing character: {ref_name!r}")
    if "//" in ref_name or ".." in ref_name or "@{" in ref_name:
        raise ValueError(f"Git ref name contains forbidden sequence: {ref_name!r}")
    parts = ref_name.split("/")
    if len(parts) < 3 or parts[0] != "refs":
        raise ValueError(f"Git ref name must have at least 3 components: {ref_name!r}")
    if parts[1] not in ("heads", "tags", "remotes", "notes", "replace", "bisect"):
        raise ValueError(f"Unexpected git ref namespace {parts[1]!r} in {ref_name!r}")
    for comp in parts[1:]:
        if not comp:
            raise ValueError(f"Empty component in git ref name: {ref_name!r}")
        if comp == "@" or comp.startswith(".") or comp.endswith(".") or comp.endswith(".lock"):
            raise ValueError(f"Invalid component {comp!r} in git ref name: {ref_name!r}")
        for ch in comp:
            code = ord(ch)
            if code <= 0x20 or code >= 0x7F or ch in "~^:?*[\\":
                raise ValueError(f"Forbidden character in git ref name: {ref_name!r}")
    return ref_name


def _validate_git_ref_dir_component(comp, rel_display):
    if not comp or comp == "@" or comp.startswith(".") or comp.endswith(".") or comp.endswith(".lock"):
        raise ValueError(f"Invalid git ref directory component {comp!r} at {rel_display!r}")
    if ".." in comp or "@{" in comp:
        raise ValueError(f"Forbidden sequence in git ref directory component at {rel_display!r}")
    for ch in comp:
        code = ord(ch)
        if code <= 0x20 or code >= 0x7F or ch in "~^:?*[\\":
            raise ValueError(f"Forbidden character in git ref directory component at {rel_display!r}")


def _validate_git_ref_file_content(file_path, label):
    _, raw, _ = read_regular_file_bytes(str(file_path), max_bytes=4096)
    text = decode_strict_utf8_text(raw, label, require_trailing_lf=True)
    line = text[:-1]
    if "\n" in line:
        raise ValueError(f"{label}: expected single line")
    if line.startswith("ref: "):
        validate_git_ref_name(line[5:])
    elif _GIT_SHA1_RE.match(line):
        return
    else:
        raise ValueError(f"{label}: invalid git ref content")


def validate_git_directory(git_dir):
    """Strict structural validation of top-level .git directory when present."""
    git_st = os.lstat(str(git_dir))
    if stat.S_ISLNK(git_st.st_mode) or not stat.S_ISDIR(git_st.st_mode):
        raise ValueError(".git must be a non-symlink directory")

    # Validate required HEAD and config files first
    head_path = git_dir / "HEAD"
    config_path = git_dir / "config"
    if _lstat_or_none(str(head_path)) is None:
        raise ValueError(".git/HEAD is missing")
    if _lstat_or_none(str(config_path)) is None:
        raise ValueError(".git/config is missing")

    _validate_git_ref_file_content(head_path, ".git/HEAD")

    _, cfg_raw, _ = read_regular_file_bytes(str(config_path), max_bytes=1024 * 1024)
    cfg_text = decode_strict_utf8_text(cfg_raw, ".git/config", require_trailing_lf=False)
    has_core = any(line.strip() == "[core]" for line in cfg_text.split("\n"))
    require(has_core, ".git/config must contain a [core] section")

    git_root_str = str(git_dir)
    saw_objects = False
    saw_refs = False

    for dirpath, dirnames, filenames in os.walk(
        git_root_str,
        topdown=True,
        onerror=_raise_walk_error,
        followlinks=False,
    ):
        rel_dir = os.path.relpath(dirpath, git_root_str)
        rel_dir_posix = "" if rel_dir == "." else rel_dir.replace(os.sep, "/")

        # Check all directory and file entries for symlinks, non-regular types, and .py files
        for dname in dirnames:
            dpath = os.path.join(dirpath, dname)
            dst = os.lstat(dpath)
            if stat.S_ISLNK(dst.st_mode):
                raise ValueError(f"Symlink directory forbidden inside .git: .git/{rel_dir_posix}/{dname}")
            if not stat.S_ISDIR(dst.st_mode):
                raise ValueError(f"Non-directory entry inside .git: .git/{rel_dir_posix}/{dname}")

        for fname in filenames:
            fpath = os.path.join(dirpath, fname)
            fst = os.lstat(fpath)
            if stat.S_ISLNK(fst.st_mode):
                raise ValueError(f"Symlink file forbidden inside .git: .git/{rel_dir_posix}/{fname}")
            if not stat.S_ISREG(fst.st_mode):
                raise ValueError(f"Non-regular file forbidden inside .git: .git/{rel_dir_posix}/{fname}")
            if fname.lower().endswith(".py"):
                raise ValueError(f"Python file forbidden inside .git: .git/{rel_dir_posix}/{fname}")

        if rel_dir_posix == "":
            for dname in dirnames:
                if dname not in ALLOWED_GIT_TOP_DIRS:
                    raise ValueError(f"Unexpected top-level .git directory: {dname!r}")
                if dname == "objects":
                    saw_objects = True
                elif dname == "refs":
                    saw_refs = True
            for fname in filenames:
                if fname not in ALLOWED_GIT_TOP_FILES:
                    raise ValueError(f"Unexpected top-level .git file: {fname!r}")

        elif rel_dir_posix == "objects":
            if filenames:
                raise ValueError(f"Unexpected file directly in .git/objects: {filenames[0]!r}")
            for dname in dirnames:
                if dname not in ("info", "pack") and not _GIT_OBJ_FANOUT_RE.match(dname):
                    raise ValueError(f"Unexpected directory in .git/objects: {dname!r}")

        elif rel_dir_posix == "objects/info":
            for dname in dirnames:
                if dname != "commit-graphs":
                    raise ValueError(f"Unexpected directory in .git/objects/info: {dname!r}")
            for fname in filenames:
                if fname not in ALLOWED_GIT_OBJECTS_INFO_FILES:
                    raise ValueError(f"Unexpected file in .git/objects/info: {fname!r}")

        elif rel_dir_posix == "objects/info/commit-graphs":
            if dirnames:
                raise ValueError(f"Unexpected directory in .git/objects/info/commit-graphs: {dirnames[0]!r}")
            for fname in filenames:
                if not _GIT_COMMIT_GRAPH_FILE_RE.match(fname):
                    raise ValueError(f"Unexpected file in .git/objects/info/commit-graphs: {fname!r}")

        elif rel_dir_posix == "objects/pack":
            if dirnames:
                raise ValueError(f"Unexpected directory in .git/objects/pack: {dirnames[0]!r}")
            for fname in filenames:
                if not _GIT_PACK_FILE_RE.match(fname):
                    raise ValueError(f"Unexpected file in .git/objects/pack: {fname!r}")

        elif rel_dir_posix.startswith("objects/"):
            sub = rel_dir_posix[len("objects/"):]
            if not _GIT_OBJ_FANOUT_RE.match(sub):
                raise ValueError(f"Unexpected .git/objects subtree: {rel_dir_posix!r}")
            if dirnames:
                raise ValueError(f"Unexpected nested directory inside .git/{rel_dir_posix}")
            for fname in filenames:
                if not _GIT_OBJ_NAME_RE.match(fname):
                    raise ValueError(f"Unexpected loose object filename in .git/{rel_dir_posix}: {fname!r}")

        elif rel_dir_posix == "refs" or rel_dir_posix.startswith("refs/"):
            for dname in dirnames:
                _validate_git_ref_dir_component(dname, f".git/{rel_dir_posix}/{dname}")
            for fname in filenames:
                ref_full = f"{rel_dir_posix}/{fname}"
                validate_git_ref_name(ref_full)
                _validate_git_ref_file_content(Path(dirpath) / fname, f".git/{ref_full}")

        elif rel_dir_posix == "info":
            if dirnames:
                raise ValueError(f"Unexpected directory in .git/info: {dirnames[0]!r}")
            for fname in filenames:
                if fname not in ALLOWED_GIT_INFO_FILES:
                    raise ValueError(f"Unexpected file in .git/info: {fname!r}")

        elif rel_dir_posix == "hooks":
            if dirnames:
                raise ValueError(f"Unexpected directory in .git/hooks: {dirnames[0]!r}")

        elif rel_dir_posix == "logs":
            for dname in dirnames:
                if dname != "refs":
                    raise ValueError(f"Unexpected directory in .git/logs: {dname!r}")
            for fname in filenames:
                if fname != "HEAD":
                    raise ValueError(f"Unexpected file in .git/logs: {fname!r}")

        elif rel_dir_posix == "logs/refs" or rel_dir_posix.startswith("logs/refs/"):
            ref_base = rel_dir_posix[len("logs/"):]
            for dname in dirnames:
                _validate_git_ref_dir_component(dname, f".git/{rel_dir_posix}/{dname}")
            for fname in filenames:
                validate_git_ref_name(f"{ref_base}/{fname}")

    require(saw_objects, ".git/objects directory is missing")
    require(saw_refs, ".git/refs directory is missing")


def scan_repository_inventory(repo_root, *, allow_missing_canonical_figure=False):
    """
    Recursively scan repo_root with followlinks=False and onerror raising ValueError.
    Enforces zero symlink dirs/files, zero non-regular files, zero surplus files/dirs,
    and strict .git validation when .git is present.
    Returns the set of discovered repo-relative POSIX file paths.
    """
    root_str = str(repo_root)
    root_st = os.lstat(root_str)
    if stat.S_ISLNK(root_st.st_mode) or not stat.S_ISDIR(root_st.st_mode):
        raise ValueError(f"Repository root is not a real directory: {root_str!r}")

    found_dirs = set()
    found_files = set()

    for dirpath, dirnames, filenames in os.walk(
        root_str,
        topdown=True,
        onerror=_raise_walk_error,
        followlinks=False,
    ):
        rel_dir = os.path.relpath(dirpath, root_str)
        rel_dir_posix = "" if rel_dir == "." else rel_dir.replace(os.sep, "/")

        if rel_dir_posix == "":
            if ".git" in filenames:
                raise ValueError(".git must be a real directory, not a file or symlink")
            if ".git" in dirnames:
                validate_git_directory(repo_root / ".git")
                dirnames.remove(".git")

        for dname in dirnames:
            dpath = os.path.join(dirpath, dname)
            dst = os.lstat(dpath)
            if stat.S_ISLNK(dst.st_mode):
                raise ValueError(f"Symlink directory forbidden in repository: {dpath!r}")
            if not stat.S_ISDIR(dst.st_mode):
                raise ValueError(f"Non-directory entry in repository: {dpath!r}")
            rel_sub = dname if rel_dir_posix == "" else f"{rel_dir_posix}/{dname}"
            if rel_sub not in EXPECTED_REPO_DIRS:
                raise ValueError(f"Surplus repository directory: {rel_sub!r}")
            found_dirs.add(rel_sub)

        for fname in filenames:
            fpath = os.path.join(dirpath, fname)
            fst = os.lstat(fpath)
            if stat.S_ISLNK(fst.st_mode):
                raise ValueError(f"Symlink file forbidden in repository: {fpath!r}")
            if not stat.S_ISREG(fst.st_mode):
                raise ValueError(f"Non-regular file forbidden in repository: {fpath!r}")
            rel_file = fname if rel_dir_posix == "" else f"{rel_dir_posix}/{fname}"
            if rel_file not in EXPECTED_REPO_FILES:
                raise ValueError(f"Surplus repository file: {rel_file!r}")
            found_files.add(rel_file)

    missing_dirs = sorted(EXPECTED_REPO_DIRS - found_dirs)
    if missing_dirs:
        raise ValueError(f"Missing expected repository directories: {missing_dirs}")

    missing_files = EXPECTED_REPO_FILES - found_files
    if allow_missing_canonical_figure:
        missing_files = missing_files - {"figures/diagnostic.png"}
    if missing_files:
        raise ValueError(f"Missing expected repository files: {sorted(missing_files)}")

    return found_files


def collect_protected_inodes(repo_root, *, exclude_rel_paths=()):
    """
    Collect (st_dev, st_ino) for all repository directories, non-excluded
    repository files, and all entries inside .git/ (if present).
    """
    exclude = set(exclude_rel_paths)
    inodes = set()
    root_str = str(repo_root)
    rst = os.lstat(root_str)
    inodes.add((rst.st_dev, rst.st_ino))

    for dirpath, dirnames, filenames in os.walk(
        root_str,
        topdown=True,
        onerror=_raise_walk_error,
        followlinks=False,
    ):
        rel_dir = os.path.relpath(dirpath, root_str)
        rel_dir_posix = "" if rel_dir == "." else rel_dir.replace(os.sep, "/")
        for dname in dirnames:
            dst = os.lstat(os.path.join(dirpath, dname))
            inodes.add((dst.st_dev, dst.st_ino))
        for fname in filenames:
            rel_file = fname if rel_dir_posix == "" else f"{rel_dir_posix}/{fname}"
            if rel_file in exclude:
                continue
            fst = os.lstat(os.path.join(dirpath, fname))
            inodes.add((fst.st_dev, fst.st_ino))
    return inodes


# -----------------------------------------------------------------------------
# Full pure-stdlib PNG structural validator
# -----------------------------------------------------------------------------
def _paeth_predictor(a, b, c):
    p = a + b - c
    pa = abs(p - a)
    pb = abs(p - b)
    pc = abs(p - c)
    if pa <= pb and pa <= pc:
        return a
    if pb <= pc:
        return b
    return c


def _unfilter_scanlines_1bpp(raw, width, height, bit_depth):
    """Unfilter non-interlaced indexed PNG scanlines and return max palette index."""
    row_bytes = (width * bit_depth + 7) // 8
    stride = 1 + row_bytes
    prev_row = bytearray(row_bytes)
    max_index = 0
    for r in range(height):
        base = r * stride
        ftype = raw[base]
        cur_row = bytearray(raw[base + 1 : base + stride])
        if ftype == 0:
            pass
        elif ftype == 1:
            for i in range(1, row_bytes):
                cur_row[i] = (cur_row[i] + cur_row[i - 1]) & 0xFF
        elif ftype == 2:
            for i in range(row_bytes):
                cur_row[i] = (cur_row[i] + prev_row[i]) & 0xFF
        elif ftype == 3:
            cur_row[0] = (cur_row[0] + (prev_row[0] >> 1)) & 0xFF
            for i in range(1, row_bytes):
                cur_row[i] = (cur_row[i] + ((cur_row[i - 1] + prev_row[i]) >> 1)) & 0xFF
        elif ftype == 4:
            cur_row[0] = (cur_row[0] + _paeth_predictor(0, prev_row[0], 0)) & 0xFF
            for i in range(1, row_bytes):
                cur_row[i] = (cur_row[i] + _paeth_predictor(cur_row[i - 1], prev_row[i], prev_row[i - 1])) & 0xFF
        else:
            raise ValueError(f"Invalid PNG filter byte {ftype} at row {r}")

        if bit_depth == 8:
            row_max = max(cur_row) if cur_row else 0
            if row_max > max_index:
                max_index = row_max
        else:
            mask = (1 << bit_depth) - 1
            pixels_per_byte = 8 // bit_depth
            px_seen = 0
            for byte_val in cur_row:
                for shift_idx in range(pixels_per_byte - 1, -1, -1):
                    if px_seen >= width:
                        break
                    idx_val = (byte_val >> (shift_idx * bit_depth)) & mask
                    if idx_val > max_index:
                        max_index = idx_val
                    px_seen += 1
        prev_row = cur_row
    return max_index


def validate_png_structure(png_bytes, *, max_bytes=MAX_PNG_BYTES, check_indexed_pixels=True):
    """
    Full pure-stdlib PNG structural validator:
      - size <= max_bytes and PNG magic
      - [A-Za-z]{4} chunk type syntax and CRC32
      - unique IHDR (first chunk) with valid fields
      - unknown critical chunk rejection (ctype[0] & 0x20 == 0)
      - PLTE forbidden on grayscale (0, 4), required & capped on indexed (3)
      - contiguous IDAT chunks, zlib eof + empty unused_data + empty unconsumed_tail
      - exact scanline byte length & valid filter bytes (0..4) for non-interlaced and Adam7
      - empty IEND with zero trailing bytes
      - palette index bounds check for non-interlaced indexed PNGs
    Returns metadata dict with width, height, bit_depth, color_type, interlace, palette_entries.
    """
    if type(png_bytes) is not bytes:
        raise ValueError("PNG payload must be bytes")
    if len(png_bytes) == 0:
        raise ValueError("PNG payload is empty")
    if len(png_bytes) > max_bytes:
        raise ValueError(f"PNG size {len(png_bytes)} exceeds limit {max_bytes}")
    if len(png_bytes) < 8 or png_bytes[:8] != _PNG_MAGIC:
        raise ValueError("Invalid PNG magic header")

    offset = 8
    total_len = len(png_bytes)
    ihdr_info = None
    seen_plte = False
    palette_entries = 0
    seen_idat = False
    idat_finished = False
    seen_iend = False
    idat_parts = []
    chunk_index = 0

    while offset < total_len:
        if seen_iend:
            raise ValueError("Trailing bytes after PNG IEND chunk")
        if offset + 12 > total_len:
            raise ValueError("Truncated PNG chunk header")
        length = struct.unpack(">I", png_bytes[offset : offset + 4])[0]
        if length > 0x7FFFFFFF:
            raise ValueError("PNG chunk length exceeds 2^31 - 1")
        ctype = png_bytes[offset + 4 : offset + 8]
        for b in ctype:
            if not ((65 <= b <= 90) or (97 <= b <= 122)):
                raise ValueError(f"Invalid PNG chunk type bytes: {ctype!r}")
        data_start = offset + 8
        data_end = data_start + length
        crc_end = data_end + 4
        if crc_end > total_len:
            raise ValueError(f"Truncated PNG chunk {ctype!r}")
        data = png_bytes[data_start:data_end]
        expected_crc = struct.unpack(">I", png_bytes[data_end:crc_end])[0]
        actual_crc = zlib.crc32(ctype)
        actual_crc = zlib.crc32(data, actual_crc) & 0xFFFFFFFF
        if actual_crc != expected_crc:
            raise ValueError(f"PNG CRC32 mismatch in chunk {ctype!r}")

        is_critical = (ctype[0] & 0x20) == 0
        if is_critical and ctype not in (b"IHDR", b"PLTE", b"IDAT", b"IEND"):
            raise ValueError(f"Unknown critical PNG chunk: {ctype!r}")

        if chunk_index == 0:
            if ctype != b"IHDR":
                raise ValueError(f"First PNG chunk must be IHDR, got {ctype!r}")
        elif ctype == b"IHDR":
            raise ValueError("Duplicate PNG IHDR chunk")

        if ctype == b"IHDR":
            if length != 13:
                raise ValueError(f"Invalid PNG IHDR length {length}")
            width, height, bit_depth, color_type, compression, filter_method, interlace = struct.unpack(
                ">IIBBBBB", data
            )
            if width == 0 or height == 0 or width > MAX_PNG_DIM or height > MAX_PNG_DIM:
                raise ValueError(f"Invalid PNG dimensions {width}x{height}")
            if color_type not in _PNG_VALID_COLOR_DEPTHS:
                raise ValueError(f"Invalid PNG color type {color_type}")
            if bit_depth not in _PNG_VALID_COLOR_DEPTHS[color_type]:
                raise ValueError(f"Invalid PNG bit depth {bit_depth} for color type {color_type}")
            if compression != 0 or filter_method != 0 or interlace not in (0, 1):
                raise ValueError("Invalid PNG IHDR compression/filter/interlace fields")
            ihdr_info = {
                "width": width,
                "height": height,
                "bit_depth": bit_depth,
                "color_type": color_type,
                "interlace": interlace,
            }

        elif ctype == b"PLTE":
            if seen_plte:
                raise ValueError("Duplicate PNG PLTE chunk")
            if seen_idat:
                raise ValueError("PNG PLTE chunk appeared after IDAT")
            color_type = ihdr_info["color_type"]
            bit_depth = ihdr_info["bit_depth"]
            if color_type in (0, 4):
                raise ValueError(f"PNG PLTE chunk forbidden for grayscale color type {color_type}")
            if length == 0 or length % 3 != 0 or length > 768:
                raise ValueError(f"Invalid PNG PLTE length {length}")
            if color_type == 3 and length > 3 * (1 << bit_depth):
                raise ValueError(f"PNG PLTE length {length} exceeds 3 * 2^{bit_depth}")
            seen_plte = True
            palette_entries = length // 3

        elif ctype == b"IDAT":
            if idat_finished:
                raise ValueError("Non-contiguous PNG IDAT chunks")
            seen_idat = True
            idat_parts.append(data)

        elif ctype == b"IEND":
            if length != 0:
                raise ValueError(f"PNG IEND chunk must be empty, got {length} bytes")
            if seen_idat:
                idat_finished = True
            seen_iend = True

        else:
            if seen_idat:
                idat_finished = True
            if ctype == b"tRNS" and ihdr_info["color_type"] == 3:
                if not seen_plte:
                    raise ValueError("PNG tRNS appeared before PLTE in indexed image")
                if length > palette_entries:
                    raise ValueError("PNG tRNS length exceeds PLTE entry count")

        offset = crc_end
        chunk_index += 1

    if ihdr_info is None:
        raise ValueError("Missing PNG IHDR chunk")
    if not seen_iend:
        raise ValueError("Missing PNG IEND chunk")
    if offset != total_len:
        raise ValueError("Trailing bytes after PNG IEND chunk")
    if not seen_idat:
        raise ValueError("Missing PNG IDAT chunk")
    if ihdr_info["color_type"] == 3 and not seen_plte:
        raise ValueError("Indexed PNG missing required PLTE chunk")

    width = ihdr_info["width"]
    height = ihdr_info["height"]
    bit_depth = ihdr_info["bit_depth"]
    color_type = ihdr_info["color_type"]
    interlace = ihdr_info["interlace"]
    bpp = _PNG_CHANNELS[color_type] * bit_depth

    if interlace == 0:
        row_bytes = (width * bpp + 7) // 8
        expected_decompressed = height * (1 + row_bytes)
    else:
        expected_decompressed = 0
        for x0, y0, dx, dy in _ADAM7_PASSES:
            pw = (width - x0 + dx - 1) // dx if width > x0 else 0
            ph = (height - y0 + dy - 1) // dy if height > y0 else 0
            if pw > 0 and ph > 0:
                expected_decompressed += ph * (1 + (pw * bpp + 7) // 8)

    if expected_decompressed > MAX_PNG_DECOMPRESSED_BYTES:
        raise ValueError("PNG decompressed image exceeds safety limit")

    compressed = b"".join(idat_parts)
    decomp = zlib.decompressobj()
    try:
        raw_scanlines = decomp.decompress(compressed, expected_decompressed + 1)
        tail = decomp.flush()
    except zlib.error as exc:
        raise ValueError(f"PNG zlib decompression failed: {exc}") from exc
    if tail:
        raw_scanlines += tail
    if not decomp.eof:
        raise ValueError("PNG zlib stream did not reach EOF")
    if decomp.unused_data:
        raise ValueError("PNG zlib stream has trailing unused data")
    if decomp.unconsumed_tail:
        raise ValueError("PNG zlib stream has unconsumed tail bytes")
    if len(raw_scanlines) != expected_decompressed:
        raise ValueError(
            f"PNG decompressed byte count {len(raw_scanlines)} != expected {expected_decompressed}"
        )

    if interlace == 0:
        stride = 1 + (width * bpp + 7) // 8
        for r in range(height):
            fb = raw_scanlines[r * stride]
            if fb > 4:
                raise ValueError(f"Invalid PNG scanline filter byte {fb} at row {r}")
        if color_type == 3 and check_indexed_pixels:
            max_idx = _unfilter_scanlines_1bpp(raw_scanlines, width, height, bit_depth)
            if max_idx >= palette_entries:
                raise ValueError(f"PNG palette index {max_idx} out of bounds for {palette_entries} entries")
    else:
        pos = 0
        for x0, y0, dx, dy in _ADAM7_PASSES:
            pw = (width - x0 + dx - 1) // dx if width > x0 else 0
            ph = (height - y0 + dy - 1) // dy if height > y0 else 0
            if pw > 0 and ph > 0:
                stride = 1 + (pw * bpp + 7) // 8
                for r in range(ph):
                    fb = raw_scanlines[pos + r * stride]
                    if fb > 4:
                        raise ValueError(f"Invalid interlaced PNG filter byte {fb}")
                pos += ph * stride

    ihdr_info["palette_entries"] = palette_entries
    return ihdr_info


# -----------------------------------------------------------------------------
# Single-read bytes_cache release integrity verification
# -----------------------------------------------------------------------------
def validate_sha256sums_bytes(raw, bytes_cache, *, allow_missing_canonical_figure=False):
    """
    Validate SHA256SUMS strict sorted format, exact file set, and digests
    against single-read bytes_cache.
    """
    text = decode_strict_utf8_text(raw, "SHA256SUMS", require_trailing_lf=True)
    lines = text[:-1].split("\n")
    require(len(lines) > 0, "SHA256SUMS must not be empty")

    entries = {}
    ordered_paths = []
    for line_no, line in enumerate(lines, start=1):
        m = _SHA256SUMS_LINE_RE.match(line)
        if not m:
            raise ValueError(f"SHA256SUMS line {line_no} has invalid format")
        digest, rel_path = m.group(1), m.group(2)
        if rel_path in entries:
            raise ValueError(f"SHA256SUMS duplicate path {rel_path!r}")
        entries[rel_path] = digest
        ordered_paths.append(rel_path)

    if ordered_paths != sorted(ordered_paths):
        raise ValueError("SHA256SUMS entries are not strictly sorted")

    actual_set = set(ordered_paths)
    if actual_set != EXPECTED_SHA256SUMS_FILES:
        missing = sorted(EXPECTED_SHA256SUMS_FILES - actual_set)
        extra = sorted(actual_set - EXPECTED_SHA256SUMS_FILES)
        raise ValueError(f"SHA256SUMS file set mismatch: missing={missing}, extra={extra}")

    for rel_path, expected_digest in entries.items():
        if rel_path == "figures/diagnostic.png" and allow_missing_canonical_figure and rel_path not in bytes_cache:
            if expected_digest != IMMUTABLE_RELEASE_SHA256[rel_path]:
                raise ValueError("SHA256SUMS digest for figures/diagnostic.png does not match pinned digest")
            continue
        if rel_path not in bytes_cache:
            raise ValueError(f"SHA256SUMS references uncached file {rel_path!r}")
        actual_digest = hashlib.sha256(bytes_cache[rel_path]).hexdigest()
        if actual_digest != expected_digest:
            raise ValueError(f"SHA256SUMS mismatch for {rel_path!r}")

    return entries


def verify_release_integrity(
    repo_root,
    *,
    bytes_cache=None,
    allow_missing_canonical_figure=False,
    validate_png=True,
):
    """
    Verify complete repository release integrity using a single-read bytes_cache:
      1. Recursive repository inventory scan + strict .git validation
      2. Populate bytes_cache ONCE for every repository file not already cached
      3. Closed-schema .zenodo.json + ISO 7064 MOD 11-2 ORCID validation
      4. Strict sorted SHA256SUMS format + digest verification
      5. Pinned IMMUTABLE_RELEASE_SHA256 verification (immune to local SHA256SUMS edits)
      6. Pure-stdlib PNG structural validation of figures/diagnostic.png (if present)
    Returns bytes_cache.
    """
    if bytes_cache is None:
        bytes_cache = {}

    found_files = scan_repository_inventory(
        repo_root,
        allow_missing_canonical_figure=allow_missing_canonical_figure,
    )

    for rel_path in sorted(found_files):
        if rel_path not in bytes_cache:
            _, data, _ = read_regular_file_bytes(str(repo_root / rel_path))
            bytes_cache[rel_path] = data

    validate_zenodo_metadata_bytes(bytes_cache[".zenodo.json"])
    validate_sha256sums_bytes(
        bytes_cache["SHA256SUMS"],
        bytes_cache,
        allow_missing_canonical_figure=allow_missing_canonical_figure,
    )

    for rel_path, pinned_sha in sorted(IMMUTABLE_RELEASE_SHA256.items()):
        if rel_path == "figures/diagnostic.png" and allow_missing_canonical_figure and rel_path not in bytes_cache:
            continue
        actual_sha = hashlib.sha256(bytes_cache[rel_path]).hexdigest()
        if actual_sha != pinned_sha:
            raise ValueError(f"Immutable release digest mismatch for {rel_path!r}")

    if validate_png and "figures/diagnostic.png" in bytes_cache:
        validate_png_structure(bytes_cache["figures/diagnostic.png"])

    return bytes_cache


def normalize_alias_name(name):
    """Normalize a path component with Unicode NFC + lowercase for alias detection."""
    return unicodedata.normalize("NFC", name).lower()
