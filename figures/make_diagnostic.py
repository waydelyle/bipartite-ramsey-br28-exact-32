"""Generate figures/diagnostic.png from witnesses/w8_31.txt after full validation."""
import argparse
import json
import math
from pathlib import Path
import re
import sys
import tempfile

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.ticker import FuncFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_WITNESS = ROOT / "witnesses" / "w8_31.txt"
DEFAULT_OUT = ROOT / "figures" / "diagnostic.png"
EXPECTED_HIST = [9300, 0, 372000, 1302000, 2938800, 2522625, 697500, 46500, 0]
_ORCID_RE = re.compile(r"^[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]$", re.ASCII)
_POP16 = np.array([i.bit_count() for i in range(65536)], dtype=np.uint8)

ink = "#132e43"
blue = "#1c6681"
red = "#c04532"
soft = "#e6f0f4"

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "text.color": ink,
    "axes.labelcolor": ink,
    "xtick.color": ink,
    "ytick.color": ink,
})


def _require(cond, msg):
    if not cond:
        raise ValueError(msg)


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


def validate_zenodo_metadata(path):
    raw = Path(path).read_bytes()
    _require(b"\x00" not in raw, f"NUL byte in {path}")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"invalid UTF-8 in {path}") from exc
    data = loads_strict_json(text)
    _require(isinstance(data, dict), ".zenodo.json root must be an object")
    expected_keys = {
        "title",
        "upload_type",
        "license",
        "creators",
        "description",
        "keywords",
    }
    _require(set(data.keys()) == expected_keys, f"unexpected .zenodo.json keys: {sorted(data.keys())}")
    for field in ("title", "upload_type", "license", "description"):
        val = data[field]
        _require(isinstance(val, str) and bool(val.strip()), f".zenodo.json {field} must be non-empty str")
    creators = data["creators"]
    _require(isinstance(creators, list) and len(creators) >= 1, "creators must be non-empty list")
    found = False
    for creator in creators:
        _require(isinstance(creator, dict), "creator must be object")
        _require(set(creator.keys()).issubset({"name", "affiliation", "orcid"}), "unexpected creator key")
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
            _require(isinstance(orcid, str) and bool(_ORCID_RE.fullmatch(orcid)), "invalid ORCID")
            _require(_valid_orcid_checksum(orcid), f"invalid ORCID checksum: {orcid!r}")
        if creator["name"] == "Lyle, Wayde":
            _require(creator.get("orcid") == "0009-0002-3379-4540", "ORCID mismatch for Lyle, Wayde")
            found = True
    _require(found, "missing creator Lyle, Wayde")
    keywords = data["keywords"]
    _require(isinstance(keywords, list) and len(keywords) >= 1, ".zenodo.json keywords must be non-empty list")
    seen_kw = set()
    for kw in keywords:
        _require(isinstance(kw, str) and bool(kw.strip()), "keyword must be non-empty str")
        _require(kw not in seen_kw, f"duplicate keyword: {kw!r}")
        seen_kw.add(kw)
    json.dumps(data, allow_nan=False)
    return data


def compute_exact_blue_histogram(data):
    """Exhaustively compute the 8-column common blue row distribution for a 31x31 binary matrix."""
    n = 31
    t = 8
    col_blue = np.zeros(n, dtype=np.uint32)
    for r in range(n):
        for c in range(n):
            if int(data[r, c]) == 0:
                col_blue[c] |= np.uint32(1 << r)

    hist = np.zeros(n + 1, dtype=np.int64)
    # Chunk over the first chosen column c0 to bound peak memory
    for c0 in range(n - t + 1):
        masks = np.array([col_blue[c0]], dtype=np.uint32)
        last = np.array([c0], dtype=np.uint8)
        for k in range(2, t + 1):
            rem = t - k
            max_last = n - 1 - rem
            counts = np.maximum(0, max_last - last.astype(np.int32))
            total = int(counts.sum())
            parent_idx = np.repeat(np.arange(len(last), dtype=np.int32), counts)
            starts = np.cumsum(counts) - counts
            within = np.arange(total, dtype=np.int32) - np.repeat(starts, counts)
            nxt = (last[parent_idx] + 1 + within).astype(np.uint8)
            masks = masks[parent_idx] & col_blue[nxt]
            last = nxt
        pc = _POP16[masks & np.uint32(0xFFFF)] + _POP16[masks >> np.uint32(16)]
        hist += np.bincount(pc, minlength=n + 1)

    _require(int(hist.sum()) == math.comb(n, t), "subset count mismatch in blue histogram")
    _require(int(hist[8:].sum()) == 0, f"blue K(8,8) detected: {int(hist[8:].sum())} subsets have >= 8 blue rows")
    return [int(x) for x in hist[:9]]


def load_and_validate_witness(path):
    p = Path(path)
    raw = p.read_bytes()
    _require(len(raw) > 0, f"{p}: empty witness file")
    _require(b"\x00" not in raw, f"{p}: NUL byte present")
    _require(b"\r" not in raw, f"{p}: CR present (LF only)")
    _require(raw.endswith(b"\n"), f"{p}: missing trailing newline")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{p}: invalid UTF-8") from exc

    lines = text[:-1].split("\n")
    _require(len(lines) == 31, f"{p}: expected 31 rows, got {len(lines)}")
    rows = []
    for r, line in enumerate(lines):
        _require(len(line) == 31, f"{p}: row {r} length {len(line)} != 31")
        row_vals = []
        for c, ch in enumerate(line):
            _require(ch in ("0", "1"), f"{p}: non-binary char {ch!r} at ({r},{c})")
            row_vals.append(1 if ch == "1" else 0)
        rows.append(row_vals)

    data = np.array(rows, dtype=np.int64)
    _require(data.shape == (31, 31), f"{p}: expected 31x31, got {data.shape}")
    _require(int(data.sum()) == 186, f"{p}: expected 186 red edges, got {int(data.sum())}")
    _require(np.all(data.sum(axis=0) == 6), f"{p}: every column must have red degree 6")
    _require(np.all(data.sum(axis=1) == 6), f"{p}: every row must have red degree 6")

    # Verify exact PG(2, 5) incidence on both columns and rows (and zero red K(2, 2))
    expected_gram = 5 * np.eye(31, dtype=np.int64) + np.ones((31, 31), dtype=np.int64)
    _require(np.array_equal(data.T @ data, expected_gram), f"{p}: column Gram matrix is not PG(2, 5)")
    _require(np.array_equal(data @ data.T, expected_gram), f"{p}: row Gram matrix is not PG(2, 5)")

    hist = compute_exact_blue_histogram(data)
    _require(len(hist) == 9 and sum(hist) == math.comb(31, 8), f"{p}: invalid blue histogram summary")
    _require(hist == EXPECTED_HIST, f"{p}: recomputed blue histogram {hist} != expected {EXPECTED_HIST}")
    return data, hist


def render_diagnostic(data, hist, out_path):
    fig = plt.figure(figsize=(11.6, 5.7), facecolor="white")
    fig.text(0.046, 0.92, "The 31 by 31 coloring for BR(2, 8) = 32", fontsize=20, weight="bold")
    fig.text(0.046, 0.86, "Every column pair shares one red row. No eight columns share eight blue rows.", fontsize=12)

    ax = fig.add_axes([0.048, 0.18, 0.313, 0.62])
    ax.imshow(data, cmap=ListedColormap([soft, red]), interpolation="nearest")
    ax.set_xticks([0, 10, 20, 30])
    ax.set_yticks([0, 10, 20, 30])
    ax.set_xlabel("Column index")
    ax.set_ylabel("Row index")
    ax.set_xticks(np.arange(0.5, 30, 1), minor=True)
    ax.set_yticks(np.arange(0.5, 30, 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.45)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values():
        s.set_visible(False)

    ax = fig.add_axes([0.46, 0.205, 0.51, 0.565])
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=0.75, color="#d8e2e6")
    ax.bar(range(9), hist, width=0.72, color=blue)
    ax.set_ylim(0, 3350000)
    ax.set_xlim(-0.65, 8.65)
    ax.set_yticks([0, 1e6, 2e6, 3e6])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x / 1e6)}M" if x else "0"))
    ax.set_xticks(range(9))
    ax.tick_params(length=0, pad=6)
    ax.set_ylabel("Eight-column subsets")
    ax.set_xlabel("Number of common blue rows", labelpad=8)
    for idx, val in enumerate(hist):
        label = f"{val / 1e6:.2f}M" if val >= 1e6 else f"{val:,}"
        ax.text(
            idx,
            val + 58000,
            label,
            ha="center",
            va="bottom",
            fontsize=9,
            color=red if idx == 8 else ink,
            weight="bold" if idx == 8 else "normal",
        )
    ax.axvline(7.5, lw=1.25, ls="--", color=red)
    ax.text(7.3, 3030000, "Forbidden at 8", ha="right", va="center", color=red, fontsize=10)
    for s in ax.spines.values():
        s.set_visible(False)

    fig.text(0.046, 0.038, "Red marks show the 186 incidences of PG(2, 5).", fontsize=10)
    fig.text(0.46, 0.038, "All 7,888,725 subsets checked. Exactly 46,500 share seven blue rows.", fontsize=10)

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")


def _expect_raises(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"selftest negative control did not fail as expected: {label}")


def run_selftest(witness_path):
    # Pre-validate baseline witness
    data, hist = load_and_validate_witness(witness_path)
    _require(hist == EXPECTED_HIST, "baseline witness histogram mismatch")
    base_text = Path(witness_path).read_bytes().decode("utf-8")
    base_lines = base_text[:-1].split("\n")

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)

        def check_bad_bytes(name, payload):
            bad_w = tmp_dir / name
            bad_out = tmp_dir / f"{name}.png"
            bad_w.write_bytes(payload)
            _expect_raises(lambda: load_and_validate_witness(bad_w), name)
            _require(not bad_out.exists(), f"{name}: output should not exist")

        # 1. 0->1 flip (red K(2,2))
        z_r, z_c = next((r, c) for r in range(31) for c in range(31) if base_lines[r][c] == "0")
        mut = [list(r) for r in base_lines]
        mut[z_r][z_c] = "1"
        check_bad_bytes("flip_0_to_1.txt", ("".join("".join(r) + "\n" for r in mut)).encode("utf-8"))

        # 2. 1->0 flip (blue K(8,8) + broken PG(2,5))
        mut = [list(r) for r in base_lines]
        mut[0][0] = "0"
        check_bad_bytes("flip_1_to_0.txt", ("".join("".join(r) + "\n" for r in mut)).encode("utf-8"))

        # 3. Swap 1 and 0 preserving exact 186 red edges
        mut = [list(r) for r in base_lines]
        mut[0][0] = "0"
        mut[z_r][z_c] = "1"
        check_bad_bytes("swap_186.txt", ("".join("".join(r) + "\n" for r in mut)).encode("utf-8"))

        # 4. Wrong row count
        check_bad_bytes("rows_30.txt", ("\n".join(base_lines[:-1]) + "\n").encode("utf-8"))

        # 5. Wrong column count
        bad_cols = list(base_lines)
        bad_cols[0] = bad_cols[0][:-1]
        check_bad_bytes("cols_30.txt", ("\n".join(bad_cols) + "\n").encode("utf-8"))

        # 6. Non-binary digit
        check_bad_bytes("non_binary.txt", base_text.replace("1", "2", 1).encode("utf-8"))

        # 7. Trailing space
        check_bad_bytes("trailing_space.txt", base_text.replace("\n", " \n", 1).encode("utf-8"))

        # 8. CRLF
        check_bad_bytes("crlf.txt", base_text.replace("\n", "\r\n").encode("utf-8"))

        # 9. Missing trailing newline
        check_bad_bytes("no_newline.txt", base_text.rstrip("\n").encode("utf-8"))

        # 10. Invalid UTF-8
        check_bad_bytes("bad_utf8.txt", b"\xff" + base_text.encode("utf-8"))

        # 11. Compute histogram direct negative control on corrupted 1->0 matrix
        bad_data = data.copy()
        bad_data[0, 0] = 0
        _expect_raises(lambda: compute_exact_blue_histogram(bad_data), "direct blue K(8,8) histogram check")

    # Strict JSON negative controls
    _expect_raises(lambda: loads_strict_json('{"a": 1, "a": 2}'), "JSON duplicate key")
    _expect_raises(lambda: loads_strict_json('{"a": NaN}'), "JSON NaN")
    _expect_raises(lambda: loads_strict_json('{"a": 1e400}'), "JSON overflow")
    _expect_raises(lambda: loads_strict_json('{"a": 1e-400}'), "JSON underflow")
    _expect_raises(lambda: loads_strict_json('{"a": -0.0}'), "JSON negative zero")
    print("make_diagnostic.py selftest PASS")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Validate w8_31.txt and render figures/diagnostic.png.")
    parser.add_argument("--witness", type=Path, default=None, help="Path to 31x31 PG(2,5) witness.")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT, help="Output PNG path.")
    parser.add_argument("--validate-only", action="store_true", help="Validate without writing PNG.")
    parser.add_argument("--selftest", action="store_true", help="Run built-in negative control suite.")
    args = parser.parse_args(argv)

    witness_path = DEFAULT_WITNESS if args.witness is None else args.witness
    if args.selftest:
        run_selftest(witness_path)
        return 0

    if args.witness is None and (ROOT / ".zenodo.json").is_file():
        validate_zenodo_metadata(ROOT / ".zenodo.json")

    data, hist = load_and_validate_witness(witness_path)
    if args.validate_only:
        print(f"Validated {witness_path}: 31x31 PG(2,5), hist={hist}")
        return 0

    render_diagnostic(data, hist, args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
