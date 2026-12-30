"""Generate and independently verify bottom-up certificates of red-edge lower bounds.
The sentinel INF means no valid matrix. All arithmetic is exact integer arithmetic.
"""
import argparse
from functools import cache
import json
import math
from pathlib import Path
import re
import sys

INF = 10000
MAXN = 44
MAXT = 10
TARGETS = [(5, 17), (6, 22), (7, 26), (8, 32), (9, 38), (10, 44)]
ROOT = Path(__file__).resolve().parent.parent

_CERT_LINE_RE = re.compile(
    r"^(?:0|[1-9][0-9]*)(?: (?:0|[1-9][0-9]*)){4}$",
    re.ASCII,
)
_ORCID_RE = re.compile(r"^[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]$", re.ASCII)

table = {}


def _require(cond, msg):
    if not cond:
        raise ValueError(msg)


def _require_int(val, name, *, min_value=None, max_value=None):
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"{name} must be an int, got {type(val).__name__}")
    if min_value is not None and val < min_value:
        raise ValueError(f"{name} must be >= {min_value}, got {val}")
    if max_value is not None and val > max_value:
        raise ValueError(f"{name} must be <= {max_value}, got {val}")
    return val


def _reject_json_constant(token):
    raise ValueError(f"forbidden JSON constant: {token!r}")


def _parse_strict_float(token):
    val = float(token)
    if not math.isfinite(val):
        raise ValueError(f"non-finite JSON float: {token!r}")
    if val == 0.0:
        if math.copysign(1.0, val) < 0.0:
            raise ValueError(f"negative zero JSON float: {token!r}")
        mantissa = token.lstrip("+-").split("e")[0].split("E")[0]
        if any(ch in "123456789" for ch in mantissa):
            raise ValueError(f"JSON float underflow to 0.0: {token!r}")
    return val


def _parse_strict_int(token):
    if token.startswith("-0") and (token == "-0" or token.lstrip("-") == "0"):
        raise ValueError(f"negative zero integer forbidden in JSON: {token!r}")
    return int(token)


def _validate_decoded_json_strings(obj, path="$"):
    if isinstance(obj, str):
        _require("\x00" not in obj, f"decoded NUL character forbidden in JSON string at {path}")
        _require(
            not any(0xD800 <= ord(ch) <= 0xDFFF for ch in obj),
            f"isolated UTF-16 surrogate forbidden in JSON string at {path}",
        )
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            _validate_decoded_json_strings(item, f"{path}[{idx}]")
    elif isinstance(obj, dict):
        for key, val in obj.items():
            _validate_decoded_json_strings(key, f"{path}.<key>")
            _validate_decoded_json_strings(val, f"{path}.{key}")


def _valid_orcid_checksum(orcid):
    digits = orcid.replace("-", "")
    if len(digits) != 16:
        return False
    total = 0
    for ch in digits[:15]:
        if not ch.isdigit():
            return False
        total = (total + int(ch)) * 2
    rem = total % 11
    res = (12 - rem) % 11
    expected = "X" if res == 10 else str(res)
    return digits[15] == expected


def _no_duplicate_keys(pairs):
    out = {}
    for key, val in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key!r}")
        out[key] = val
    return out


def loads_strict_json(text):
    _require(isinstance(text, str), "JSON input must be a str")
    _require("\x00" not in text, "NUL byte in JSON input")
    parsed = json.loads(
        text,
        parse_constant=_reject_json_constant,
        parse_float=_parse_strict_float,
        parse_int=_parse_strict_int,
        object_pairs_hook=_no_duplicate_keys,
    )
    _validate_decoded_json_strings(parsed)
    return parsed


def load_strict_json(path):
    raw = Path(path).read_bytes()
    _require(b"\x00" not in raw, f"NUL byte in {path}")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"invalid UTF-8 in {path}") from exc
    return loads_strict_json(text)


def dumps_strict_json(obj):
    return json.dumps(obj, allow_nan=False, indent=2)


def validate_zenodo_metadata(path):
    data = load_strict_json(path)
    _require(isinstance(data, dict), ".zenodo.json root must be an object")
    expected_keys = {
        "title",
        "upload_type",
        "license",
        "creators",
        "description",
        "keywords",
    }
    _require(
        set(data.keys()) == expected_keys,
        f".zenodo.json key mismatch: got {sorted(data.keys())}",
    )
    for field in ("title", "upload_type", "license", "description"):
        val = data[field]
        _require(isinstance(val, str) and bool(val.strip()), f".zenodo.json {field} must be non-empty str")
    creators = data["creators"]
    _require(isinstance(creators, list) and len(creators) >= 1, ".zenodo.json creators must be non-empty list")
    found_primary = False
    for creator in creators:
        _require(isinstance(creator, dict), "creator entry must be an object")
        _require(
            set(creator.keys()).issubset({"name", "affiliation", "orcid"}),
            f"unexpected creator keys: {sorted(creator.keys())}",
        )
        _require(
            isinstance(creator.get("name"), str) and bool(creator["name"].strip()),
            "creator name must be non-empty str",
        )
        if "affiliation" in creator:
            _require(
                isinstance(creator["affiliation"], str) and bool(creator["affiliation"].strip()),
                "creator affiliation must be non-empty str",
            )
        if "orcid" in creator:
            orcid = creator["orcid"]
            _require(isinstance(orcid, str) and bool(_ORCID_RE.fullmatch(orcid)), f"invalid ORCID: {orcid!r}")
            _require(_valid_orcid_checksum(orcid), f"invalid ORCID checksum: {orcid!r}")
        if creator["name"] == "Lyle, Wayde":
            _require(
                creator.get("orcid") == "0009-0002-3379-4540",
                "creator 'Lyle, Wayde' must have ORCID 0009-0002-3379-4540",
            )
            found_primary = True
    _require(found_primary, "creator 'Lyle, Wayde' missing from .zenodo.json")
    keywords = data["keywords"]
    _require(isinstance(keywords, list) and len(keywords) >= 1, ".zenodo.json keywords must be non-empty list")
    seen_kw = set()
    for kw in keywords:
        _require(isinstance(kw, str) and bool(kw.strip()), "keyword must be non-empty str")
        _require(kw not in seen_kw, f"duplicate keyword: {kw!r}")
        seen_kw.add(kw)
    dumps_strict_json(data)
    return data


def balanced_squares(n, e):
    _require_int(n, "n", min_value=1)
    _require_int(e, "e", min_value=0)
    q, r = divmod(e, n)
    return q * q * n + r * (2 * q + 1)


@cache
def cap(m, n):
    _require_int(m, "m", min_value=0)
    _require_int(n, "n", min_value=0)
    if m > n:
        return cap(n, m)
    if m <= 1:
        return m * n
    v = min(cap(m - 1, n) * m // (m - 1), cap(m, n - 1) * n // (n - 1))
    while (
        balanced_squares(m, v) - v > n * (n - 1)
        or balanced_squares(n, v) - v > m * (m - 1)
    ):
        v -= 1
    return v


def cost(points, e, m):
    # Lower convex envelope at average degree e/m, scaled by m.
    _require_int(e, "e", min_value=0)
    _require_int(m, "m", min_value=1)
    chain = []
    for i, v in points:
        while len(chain) > 1:
            (p, x), (q, y) = chain[-2:]
            if (y - x) * (i - q) < (v - y) * (q - p):
                break
            chain.pop()
        chain.append((i, v))
    if not chain or chain[0][0] * m > e or chain[-1][0] * m < e:
        return INF
    if len(chain) == 1:
        return chain[0][1] * m
    for (i, x), (j, y) in zip(chain, chain[1:]):
        if i * m <= e <= j * m:
            return ((j * m - e) * x + (e - i * m) * y + j - i - 1) // (j - i)
    raise ValueError("cost envelope interpolation failed")


def options(m, n, a, b, e, low, other, lookup_fn=None):
    fn = fixed if lookup_fn is None else lookup_fn
    pts = []
    for d in range(low, min(n, e - fn(m - 1, n, a, b)) + 1):
        if d * (other - 1) > m - 1:
            break
        bottom = fn(m - 1, n - d, a - 1, b)
        top = cap(m - 1, n - d)
        if max(bottom, e - d - (m - 1)) <= min(top, e - max(other, 1) * d):
            pts.append((d, bottom))
    return pts


def derive(m, n, a, b, lookup_fn=None):
    _require_int(m, "m", min_value=2)
    _require_int(n, "n", min_value=2)
    _require_int(a, "a", min_value=2)
    _require_int(b, "b", min_value=2)
    fn = fixed if lookup_fn is None else lookup_fn
    u = fn(m - 1, n, a, b)
    v = fn(m, n - 1, a, b)
    start = max((u * m + m - 2) // (m - 1), (v * n + n - 2) // (n - 1))
    for e in range(start, cap(m, n) + 1):
        row = max(0, e - cap(m - 1, n))
        col = max(0, e - cap(m, n - 1))
        while row * m <= e and col * n <= e:
            X = options(m, n, a, b, e, row, col, lookup_fn=fn)
            if not X:
                break
            if row < X[0][0]:
                row = X[0][0]
                continue
            Y = options(n, m, b, a, e, col, row, lookup_fn=fn)
            if not Y:
                break
            if col < Y[0][0]:
                col = Y[0][0]
                continue
            if cost(X, e, m) > m * e - balanced_squares(n, e):
                break
            if cost(Y, e, n) > n * e - balanced_squares(m, e):
                break
            return e
    return INF


@cache
def fixed(m, n, a, b):
    _require_int(m, "m", min_value=0)
    _require_int(n, "n", min_value=0)
    _require_int(a, "a", min_value=1)
    _require_int(b, "b", min_value=1)
    if m < a or n < b:
        return 0
    if a == 1:
        return m * (n - b + 1)
    if b == 1:
        return n * (m - a + 1)
    if (m, a) > (n, b):
        return fixed(n, m, b, a)
    value = derive(m, n, a, b)
    table[m, n, a, b] = value
    return value


def format_certificate(claims):
    lines = [
        f"{k[0]} {k[1]} {k[2]} {k[3]} {claims[k]}\n"
        for k in sorted(claims, key=lambda k: (sum(k[:2]), k))
    ]
    return "".join(lines)


def _lookup_from_dict(known, m, n, a, b):
    if m < a or n < b:
        return 0
    if a == 1:
        return m * (n - b + 1)
    if b == 1:
        return n * (m - a + 1)
    if (m, a) > (n, b):
        return _lookup_from_dict(known, n, m, b, a)
    return known.get((m, n, a, b), 0)


def parse_certificate_bytes(raw, source="<memory>"):
    _require(isinstance(raw, (bytes, bytearray)), f"{source}: expected bytes")
    _require(len(raw) > 0, f"{source}: empty certificate")
    _require(b"\x00" not in raw, f"{source}: NUL byte present")
    _require(b"\r" not in raw, f"{source}: CR byte present (LF only)")
    _require(raw.endswith(b"\n"), f"{source}: missing trailing newline")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{source}: invalid UTF-8") from exc
    return parse_certificate_text(text, source=source)


def parse_certificate_text(text, source="<memory>"):
    _require(isinstance(text, str) and len(text) > 0, f"{source}: empty certificate")
    _require("\x00" not in text, f"{source}: NUL byte present")
    _require("\r" not in text, f"{source}: CR present (LF only)")
    _require(text.endswith("\n"), f"{source}: missing trailing newline")
    lines = text[:-1].split("\n")
    _require(len(lines) > 0, f"{source}: no lines")
    entries = []
    seen = set()
    for lineno, line in enumerate(lines, start=1):
        _require(
            bool(_CERT_LINE_RE.fullmatch(line)),
            f"{source}: malformed syntax at line {lineno}: {line!r}",
        )
        m, n, a, b, claim = (int(tok) for tok in line.split(" "))
        _require(2 <= a <= MAXT and 2 <= b <= MAXT, f"{source}: a,b out of range at line {lineno}")
        _require(a <= m <= MAXN and b <= n <= MAXN, f"{source}: m,n out of range at line {lineno}")
        _require(0 <= claim <= INF, f"{source}: claim out of range at line {lineno}")
        _require(
            (m, a) <= (n, b),
            f"{source}: non-canonical orientation at line {lineno}: ({m},{n},{a},{b})",
        )
        key = (m, n, a, b)
        _require(key not in seen, f"{source}: duplicate state at line {lineno}: {key}")
        seen.add(key)
        entries.append((lineno, m, n, a, b, claim))
    return entries


def verify_degree_descent(known):
    l_core = _lookup_from_dict(known, 26, 15, 4, 8)
    _require(l_core >= 86, f"core lower bound L(26,15,4,8)={l_core} < 86")
    _require(26 * cap(27, 15) < 27 * 86, "step 2 degree descent inequality failed")
    _require(cap(29, 18) < 29 * 4, "step 3 (29,18) descent inequality failed")
    _require(cap(30, 22) < 30 * 5, "step 3 (30,22) descent inequality failed")
    _require(cap(31, 27) < 31 * 6, "step 3 (31,27) descent inequality failed")


def verify_certificate_entries(entries, *, mode="any", source="<memory>"):
    _require(mode in ("any", "core", "proof"), f"unsupported verification mode: {mode!r}")
    known = {}

    def lookup_so_far(m, n, a, b):
        return _lookup_from_dict(known, m, n, a, b)

    for lineno, m, n, a, b, claim in entries:
        derived = derive(m, n, a, b, lookup_fn=lookup_so_far)
        _require(
            derived >= claim,
            f"{source}: unprovable claim at line {lineno}: ({m},{n},{a},{b}) >= {claim} (derived {derived})",
        )
        known[(m, n, a, b)] = claim

    if mode == "core":
        verify_degree_descent(known)
    elif mode == "proof":
        verify_degree_descent(known)
        for t, n in TARGETS:
            lv = _lookup_from_dict(known, n, n, t, t)
            uv = cap(n, n)
            if t == 8:
                l_31_27 = _lookup_from_dict(known, 31, 27, 7, 8)
                _require(
                    l_31_27 > cap(31, 27),
                    f"{source}: proof missing L(31,27,7,8) > cap(31,27)",
                )
                _require(lv >= 192, f"{source}: proof missing L(32,32,8,8) >= 192 (got {lv})")
            else:
                _require(
                    lv > uv,
                    f"{source}: proof target BR(2,{t}) <= {n} failed (L={lv}, cap={uv})",
                )
    return known


def verify_certificate_text(text, *, mode="any", source="<memory>"):
    entries = parse_certificate_text(text, source=source)
    return verify_certificate_entries(entries, mode=mode, source=source)


def verify_certificate_file(path, *, mode="auto"):
    p = Path(path)
    resolved_mode = mode
    if mode == "auto":
        if p.name == "core.txt":
            resolved_mode = "core"
        elif p.name == "proof.txt":
            resolved_mode = "proof"
        else:
            resolved_mode = "any"
    raw = p.read_bytes()
    entries = parse_certificate_bytes(raw, source=str(p))
    return verify_certificate_entries(entries, mode=resolved_mode, source=str(p))


def generate_full_proof():
    results = []
    for t, n in TARGETS:
        lv = fixed(n, n, t, t)
        uv = cap(n, n)
        if t == 8:
            _require(lv == 192 and uv == 194, f"unexpected t=8 values: lower={lv}, cap={uv}")
        else:
            _require(lv == INF and lv > uv, f"unexpected target ({t},{n}): lower={lv}, cap={uv}")
        results.append((t, n, lv, uv))
    verify_degree_descent(table)
    return results, format_certificate(table)


def _expect_raises(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"selftest negative control did not fail as expected: {label}")


def run_selftest():
    # Pre-validate baseline seed certificate
    valid_seed = "2 3 2 3 1\n3 3 3 3 1\n3 4 3 4 1\n4 4 4 4 1\n"
    verified = verify_certificate_text(valid_seed, mode="any", source="seed")
    _require(verified[(4, 4, 4, 4)] == 1, "baseline seed verification failed")

    # Certificate negative controls
    _expect_raises(
        lambda: verify_certificate_text("2 3 2 3 2\n", mode="any"),
        "inflated claim on line 1",
    )
    _expect_raises(
        lambda: verify_certificate_text("3 3 3 3 1\n2 3 2 3 1\n", mode="any"),
        "forward reference / unsorted dependency",
    )
    _expect_raises(
        lambda: verify_certificate_text("4 4 4 4 1\n", mode="any"),
        "missing required premises",
    )
    _expect_raises(
        lambda: verify_certificate_text("2 3 2 3 1\n2 3 2 3 1\n", mode="any"),
        "duplicate state",
    )
    _expect_raises(
        lambda: verify_certificate_text("3 2 3 2 1\n", mode="any"),
        "non-canonical orientation",
    )
    _expect_raises(
        lambda: verify_certificate_text("02 3 2 3 1\n", mode="any"),
        "leading zero token",
    )
    _expect_raises(
        lambda: verify_certificate_text("+2 3 2 3 1\n", mode="any"),
        "plus-signed token",
    )
    _expect_raises(
        lambda: verify_certificate_text("2.0 3 2 3 1\n", mode="any"),
        "float token",
    )
    _expect_raises(
        lambda: verify_certificate_text("2 3 2 3 1 junk\n", mode="any"),
        "trailing junk token",
    )
    _expect_raises(
        lambda: verify_certificate_text("2 3 2 3 1 \n", mode="any"),
        "trailing whitespace",
    )
    _expect_raises(
        lambda: verify_certificate_text("2 3 2 3 1\r\n", mode="any"),
        "CRLF line ending",
    )
    _expect_raises(
        lambda: verify_certificate_text("2 3 2 3 1", mode="any"),
        "missing trailing newline",
    )
    _expect_raises(
        lambda: verify_certificate_text("45 45 2 2 1\n", mode="any"),
        "out-of-bounds dimension",
    )
    _expect_raises(
        lambda: verify_certificate_text("2 3 2 3 10001\n", mode="any"),
        "claim exceeds INF",
    )
    _expect_raises(
        lambda: verify_certificate_text("2 3 2 3 1\n", mode="core"),
        "missing core target",
    )
    _expect_raises(lambda: cap(True, 5), "bool injection in cap")
    _expect_raises(lambda: balanced_squares(5, 2.5), "float injection in balanced_squares")

    # Strict JSON negative controls
    _require(loads_strict_json('{"ok": 1, "z": 0.0}')["ok"] == 1, "valid JSON seed failed")
    _expect_raises(lambda: loads_strict_json('{"a": 1, "a": 2}'), "duplicate JSON key")
    _expect_raises(lambda: loads_strict_json('{"a": NaN}'), "JSON NaN constant")
    _expect_raises(lambda: loads_strict_json('{"a": Infinity}'), "JSON Infinity constant")
    _expect_raises(lambda: loads_strict_json('{"a": -Infinity}'), "JSON -Infinity constant")
    _expect_raises(lambda: loads_strict_json('{"a": 1e400}'), "JSON float overflow")
    _expect_raises(lambda: loads_strict_json('{"a": 1e-400}'), "JSON float underflow")
    _expect_raises(lambda: loads_strict_json('{"a": -0.0}'), "JSON negative zero")
    _expect_raises(lambda: dumps_strict_json({"x": float("nan")}), "JSON dumps NaN")
    _expect_raises(lambda: dumps_strict_json({"x": float("inf")}), "JSON dumps Inf")

    zenodo_path = ROOT / ".zenodo.json"
    if zenodo_path.exists():
        validate_zenodo_metadata(zenodo_path)
    print("certify.py selftest PASS")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Generate or verify bipartite Ramsey certificates.")
    parser.add_argument("--verify", type=Path, help="Verify a certificate file.")
    parser.add_argument(
        "--mode",
        choices=("auto", "core", "proof", "any"),
        default="auto",
        help="Verification target mode for --verify.",
    )
    parser.add_argument("--output", type=Path, help="Write generated proof certificate to this path.")
    parser.add_argument("--check-zenodo", type=Path, help="Strictly validate a .zenodo.json file.")
    parser.add_argument("--selftest", action="store_true", help="Run built-in negative control suite.")
    args = parser.parse_args(argv)

    if args.selftest:
        run_selftest()
        return 0
    if args.check_zenodo is not None:
        validate_zenodo_metadata(args.check_zenodo)
        print(f"zenodo metadata OK: {args.check_zenodo}")
        return 0
    if args.verify is not None:
        known = verify_certificate_file(args.verify, mode=args.mode)
        print(f"verified {args.verify} ({len(known)} lines)")
        return 0

    results, cert_text = generate_full_proof()
    for t, n, lv, uv in results:
        print("target", t, n, "lower", lv, "cap", uv)

    verify_certificate_text(cert_text, mode="proof", source="generated:proof.txt")

    out_path = args.output
    if out_path is None and Path.cwd().resolve() != ROOT:
        out_path = Path("proof.txt")
    if out_path is not None:
        out_path.write_text(cert_text, encoding="utf-8")
        verify_certificate_file(out_path, mode="proof")

    cert_dir = ROOT / "certificates"
    if cert_dir.is_dir():
        repo_proof = cert_dir / "proof.txt"
        _require(repo_proof.is_file(), f"missing repository certificate: {repo_proof}")
        verify_certificate_file(repo_proof, mode="proof")
        repo_proof_text = repo_proof.read_bytes().decode("utf-8")
        _require(
            repo_proof_text == cert_text,
            f"repository {repo_proof} does not match freshly derived certificate",
        )
        repo_core = cert_dir / "core.txt"
        _require(repo_core.is_file(), f"missing repository certificate: {repo_core}")
        verify_certificate_file(repo_core, mode="core")

    zenodo_path = ROOT / ".zenodo.json"
    if zenodo_path.is_file():
        validate_zenodo_metadata(zenodo_path)

    return 0


if __name__ == "__main__":
    sys.exit(main())
