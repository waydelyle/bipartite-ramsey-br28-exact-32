"""Extend PG(2, 5) to w9_33.txt and construct/verify auxiliary lower-bound witnesses."""
import argparse
from pathlib import Path
import sys

try:
    import numpy as np
except ImportError:
    np = None

ROOT = Path(__file__).resolve().parent.parent
CYCLIC_SPECS = [
    (17, 6, [0, 1, 3, 13]),
    (24, 7, [0, 23, 21, 4, 13]),
    (26, 8, [0, 1, 5, 15, 24]),
]
REPO_WITNESS_SPECS = [
    ("w5_16.txt", 16, 5, False),
    ("w6_17.txt", 17, 6, False),
    ("w7_24.txt", 24, 7, False),
    ("w8_26.txt", 26, 8, False),
    ("w8_31.txt", 31, 8, True),
    ("w9_33.txt", 33, 9, False),
    ("w10_35.txt", 35, 10, False),
    ("w10_36.txt", 36, 10, False),
    ("prior6.txt", 17, 6, False),
    ("prior7.txt", 24, 7, False),
    ("prior8.txt", 26, 8, False),
]
SINGER_PG25 = (0, 1, 3, 8, 12, 18)

_POP16 = None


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


def _pop16_table():
    global _POP16
    if _POP16 is None and np is not None:
        _POP16 = np.array([i.bit_count() for i in range(65536)], dtype=np.uint8)
    return _POP16


def parse_binary_matrix_bytes(raw, *, expected_n=None, source="<memory>"):
    _require(isinstance(raw, (bytes, bytearray)), f"{source}: expected bytes")
    _require(len(raw) > 0, f"{source}: empty matrix file")
    _require(b"\x00" not in raw, f"{source}: NUL byte present")
    _require(b"\r" not in raw, f"{source}: CR byte present (LF only)")
    _require(raw.endswith(b"\n"), f"{source}: missing trailing newline")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{source}: invalid UTF-8") from exc
    return parse_binary_matrix_text(text, expected_n=expected_n, source=source)


def parse_binary_matrix_text(text, *, expected_n=None, source="<memory>"):
    _require(isinstance(text, str) and len(text) > 0, f"{source}: empty matrix")
    _require("\x00" not in text, f"{source}: NUL byte present")
    _require("\r" not in text, f"{source}: CR present (LF only)")
    _require(text.endswith("\n"), f"{source}: missing trailing newline")
    lines = text[:-1].split("\n")
    n = len(lines)
    _require(1 <= n <= 64, f"{source}: unsupported dimension {n}")
    if expected_n is not None:
        _require_int(expected_n, "expected_n", min_value=1, max_value=64)
        _require(n == expected_n, f"{source}: row count {n} != expected {expected_n}")
    for r, row in enumerate(lines):
        _require(len(row) == n, f"{source}: row {r} length {len(row)} != {n}")
        for c, ch in enumerate(row):
            _require(ch in ("0", "1"), f"{source}: non-binary char {ch!r} at ({r},{c})")
    return lines


def load_binary_matrix(path, *, expected_n=None):
    p = Path(path)
    return parse_binary_matrix_bytes(p.read_bytes(), expected_n=expected_n, source=str(p))


def _has_blue_ktt_python(col_blue, n, t):
    full = (1 << n) - 1

    def dfs(start, picked, mask):
        if mask.bit_count() < t:
            return False
        if picked == t:
            return True
        need = t - picked
        for c in range(start, n - need + 1):
            if dfs(c + 1, picked + 1, mask & col_blue[c]):
                return True
        return False

    return dfs(0, 0, full)


def _has_blue_ktt_numpy(col_blue_list, n, t):
    pop16 = _pop16_table()
    col_blue = np.array(col_blue_list, dtype=np.uint64)

    # Fast check on first t columns to catch trivial all-blue corruptions immediately
    quick = col_blue[0]
    for c in range(1, t):
        quick &= col_blue[c]
    if int(quick).bit_count() >= t:
        return True

    def popcount_vec(arr):
        pc = pop16[arr & np.uint64(0xFFFF)] + pop16[(arr >> np.uint64(16)) & np.uint64(0xFFFF)]
        if n > 32:
            pc = pc + pop16[(arr >> np.uint64(32)) & np.uint64(0xFFFF)]
        if n > 48:
            pc = pc + pop16[(arr >> np.uint64(48)) & np.uint64(0xFFFF)]
        return pc

    max_chunk = 500000
    for c0 in range(n - t + 1):
        m0 = col_blue[c0]
        if int(m0).bit_count() < t:
            continue
        stack = [(2, np.array([m0], dtype=np.uint64), np.array([c0], dtype=np.uint8))]
        while stack:
            k, masks, last = stack.pop()
            rem = t - k
            max_last = n - 1 - rem
            counts = np.maximum(0, max_last - last.astype(np.int32))
            total = int(counts.sum())
            if total == 0:
                continue
            if total > max_chunk and len(masks) > 1:
                mid = len(masks) // 2
                stack.append((k, masks[mid:], last[mid:]))
                stack.append((k, masks[:mid], last[:mid]))
                continue
            parent_idx = np.repeat(np.arange(len(last), dtype=np.int32), counts)
            starts = np.cumsum(counts) - counts
            within = np.arange(total, dtype=np.int32) - np.repeat(starts, counts)
            nxt = (last[parent_idx] + 1 + within).astype(np.uint8)
            next_masks = masks[parent_idx] & col_blue[nxt]
            pc = popcount_vec(next_masks)
            keep = pc >= t
            if not np.any(keep):
                continue
            if k == t:
                return True
            stack.append((k + 1, next_masks[keep], nxt[keep]))
    return False


def verify_witness_matrix(lines, t, *, expected_n=None, require_pg25=False, source="<memory>"):
    _require(isinstance(lines, list) and len(lines) > 0, f"{source}: matrix lines must be non-empty list")
    n = len(lines)
    _require(1 <= n <= 64, f"{source}: unsupported dimension {n}")
    if expected_n is not None:
        _require_int(expected_n, "expected_n", min_value=1, max_value=64)
        _require(n == expected_n, f"{source}: dimension {n} != expected {expected_n}")
    _require_int(t, "t", min_value=2, max_value=n)

    full = (1 << n) - 1
    row_red = [0] * n
    col_red = [0] * n
    red_edges = 0
    for r, row in enumerate(lines):
        _require(isinstance(row, str) and len(row) == n, f"{source}: row {r} malformed")
        for c, ch in enumerate(row):
            _require(ch in ("0", "1"), f"{source}: non-binary char {ch!r} at ({r},{c})")
            if ch == "1":
                row_red[r] |= 1 << c
                col_red[c] |= 1 << r
                red_edges += 1

    # Independently check all row pairs and all column pairs for red K(2, 2)
    for r1 in range(n):
        for r2 in range(r1 + 1, n):
            inter = (row_red[r1] & row_red[r2]).bit_count()
            _require(inter <= 1, f"{source}: red K(2,2) found in rows ({r1},{r2})")
            if require_pg25:
                _require(inter == 1, f"{source}: PG(2,5) row intersection != 1 at ({r1},{r2})")

    for c1 in range(n):
        for c2 in range(c1 + 1, n):
            inter = (col_red[c1] & col_red[c2]).bit_count()
            _require(inter <= 1, f"{source}: red K(2,2) found in cols ({c1},{c2})")
            if require_pg25:
                _require(inter == 1, f"{source}: PG(2,5) col intersection != 1 at ({c1},{c2})")

    if require_pg25:
        _require(n == 31, f"{source}: PG(2,5) must be 31x31, got {n}x{n}")
        _require(red_edges == 186, f"{source}: PG(2,5) must have 186 red edges, got {red_edges}")
        _require(all(m.bit_count() == 6 for m in row_red), f"{source}: PG(2,5) row degree != 6")
        _require(all(m.bit_count() == 6 for m in col_red), f"{source}: PG(2,5) col degree != 6")

    col_blue = [full ^ col_red[c] for c in range(n)]
    if np is not None:
        has_blue = _has_blue_ktt_numpy(col_blue, n, t)
    else:
        has_blue = _has_blue_ktt_python(col_blue, n, t)
    _require(not has_blue, f"{source}: blue K({t},{t}) found")
    return {"n": n, "t": t, "red_edges": red_edges}


def build_cyclic_matrix(n, seed):
    _require_int(n, "n", min_value=2, max_value=64)
    seed_set = set()
    for s in seed:
        _require_int(s, "seed entry", min_value=0, max_value=n - 1)
        seed_set.add(s)
    return ["".join("1" if (j - i) % n in seed_set else "0" for j in range(n)) for i in range(n)]


def extend_from_w8_31(w8_lines, *, source="w8_31.txt"):
    verify_witness_matrix(w8_lines, 8, expected_n=31, require_pg25=True, source=source)
    w9_lines = [r + "00" for r in w8_lines] + ["0" * 31 + "11", "0" * 31 + "10"]
    verify_witness_matrix(w9_lines, 9, expected_n=33, source="generated:w9_33.txt")

    outputs = {"w9_33.txt": w9_lines}
    for n, t, seed in CYCLIC_SPECS:
        name = f"prior{t}.txt"
        mat = build_cyclic_matrix(n, seed)
        verify_witness_matrix(mat, t, expected_n=n, source=f"generated:{name}")
        outputs[name] = mat
    return outputs


def format_matrix(lines):
    return "".join(row + "\n" for row in lines)


def verify_repo_witnesses(witness_dir, expected_outputs=None):
    for fname, n, t, is_pg25 in REPO_WITNESS_SPECS:
        fpath = witness_dir / fname
        _require(fpath.is_file(), f"missing witness file: {fpath}")
        lines = load_binary_matrix(fpath, expected_n=n)
        verify_witness_matrix(lines, t, expected_n=n, require_pg25=is_pg25, source=str(fpath))
        if expected_outputs is not None and fname in expected_outputs:
            _require(
                lines == expected_outputs[fname],
                f"repository {fpath} does not match freshly constructed witness",
            )


def _expect_raises(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"selftest negative control did not fail as expected: {label}")


def _flip_cell(lines, r, c):
    out = list(lines)
    row = list(out[r])
    row[c] = "0" if row[c] == "1" else "1"
    out[r] = "".join(row)
    return out


def run_selftest():
    # Pre-validate baseline PG(2, 5) seed and extended witnesses
    base_w8 = build_cyclic_matrix(31, SINGER_PG25)
    outputs = extend_from_w8_31(base_w8, source="selftest:w8_31")
    prior6 = outputs["prior6.txt"]
    _require(len(outputs["w9_33.txt"]) == 33, "w9_33 dimension check failed")

    # 1. Single 0->1 flip creates red K(2, 2) in w8_31
    z_r, z_c = next((r, c) for r in range(31) for c in range(31) if base_w8[r][c] == "0")
    _expect_raises(
        lambda: verify_witness_matrix(_flip_cell(base_w8, z_r, z_c), 8, expected_n=31),
        "w8_31 0->1 red K(2,2)",
    )
    # 2. Single 1->0 flip in w8_31 breaks PG(2,5) and creates blue K(8,8) (tested without require_pg25!)
    # Find a 1->0 flip that creates blue K(8,8): flip row 0, col 0 and check all 31x31 entries if needed
    blue_mut = None
    for r in range(31):
        for c in range(31):
            if base_w8[r][c] == "1":
                cand = _flip_cell(base_w8, r, c)
                try:
                    verify_witness_matrix(cand, 8, expected_n=31, require_pg25=False)
                except ValueError:
                    blue_mut = cand
                    break
        if blue_mut is not None:
            break
    _require(blue_mut is not None, "could not construct 1-flip blue K(8,8) mutant")
    _expect_raises(
        lambda: verify_witness_matrix(blue_mut, 8, expected_n=31, require_pg25=False),
        "w8_31 1->0 blue K(8,8)",
    )
    # 3. Single 1->0 flip in prior6 (or planted blue K(6,6))
    planted_blue6 = [list(r) for r in prior6]
    for r in range(6):
        for c in range(6):
            planted_blue6[r][c] = "0"
    _expect_raises(
        lambda: verify_witness_matrix(["".join(r) for r in planted_blue6], 6, expected_n=17),
        "prior6 planted blue K(6,6)",
    )
    # 4. Edge-count-preserving swap in w8_31 rejected by extend_from_w8_31
    swapped = _flip_cell(_flip_cell(base_w8, 0, 0), z_r, z_c)
    _expect_raises(
        lambda: extend_from_w8_31(swapped, source="selftest:swapped"),
        "extend rejects swapped w8_31",
    )
    # 5. Parser negative controls
    _expect_raises(
        lambda: parse_binary_matrix_text(format_matrix(base_w8[:-1]), expected_n=31),
        "wrong row count",
    )
    bad_col = list(base_w8)
    bad_col[0] = bad_col[0][:-1]
    _expect_raises(
        lambda: parse_binary_matrix_text(format_matrix(bad_col), expected_n=31),
        "ragged row length",
    )
    _expect_raises(
        lambda: parse_binary_matrix_text(format_matrix(base_w8).replace("1", "2", 1), expected_n=31),
        "non-binary char 2",
    )
    _expect_raises(
        lambda: parse_binary_matrix_text(format_matrix(base_w8).replace("\n", " \n", 1), expected_n=31),
        "trailing space",
    )
    _expect_raises(
        lambda: parse_binary_matrix_bytes(format_matrix(base_w8).replace("\n", "\r\n").encode("utf-8"), expected_n=31),
        "CRLF line endings",
    )
    _expect_raises(
        lambda: parse_binary_matrix_bytes(format_matrix(base_w8).rstrip("\n").encode("utf-8"), expected_n=31),
        "missing trailing newline",
    )
    _expect_raises(
        lambda: verify_witness_matrix(prior6, True, expected_n=17),
        "bool injection for t",
    )
    print("extend.py selftest PASS")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Extend and verify bipartite Ramsey witness matrices.")
    parser.add_argument("--input", type=Path, help="Input w8_31.txt witness file.")
    parser.add_argument("--output-dir", type=Path, help="Directory to write extended witness files.")
    parser.add_argument("--verify-witness", type=Path, help="Verify a single witness file.")
    parser.add_argument("--t", type=int, help="Blue clique parameter t for --verify-witness.")
    parser.add_argument("--n", type=int, help="Expected square dimension n for --verify-witness.")
    parser.add_argument("--require-pg25", action="store_true", help="Require exact PG(2,5) incidence.")
    parser.add_argument("--selftest", action="store_true", help="Run built-in negative control suite.")
    args = parser.parse_args(argv)

    if args.selftest:
        run_selftest()
        return 0
    if args.verify_witness is not None:
        _require(args.t is not None, "--verify-witness requires --t")
        lines = load_binary_matrix(args.verify_witness, expected_n=args.n)
        info = verify_witness_matrix(
            lines,
            args.t,
            expected_n=args.n,
            require_pg25=args.require_pg25,
            source=str(args.verify_witness),
        )
        print(f"verified {args.verify_witness} ({info['n']}x{info['n']}, t={info['t']}, red={info['red_edges']})")
        return 0

    cwd = Path.cwd().resolve()
    repo_witness_dir = ROOT / "witnesses"
    if args.input is not None:
        in_path = args.input
    elif Path("w8_31.txt").is_file():
        in_path = Path("w8_31.txt")
    else:
        in_path = repo_witness_dir / "w8_31.txt"

    _require(in_path.is_file(), f"missing input witness: {in_path}")
    w8_lines = load_binary_matrix(in_path, expected_n=31)
    outputs = extend_from_w8_31(w8_lines, source=str(in_path))

    out_dir = args.output_dir
    if out_dir is None and args.input is None and Path("w8_31.txt").is_file() and cwd != repo_witness_dir:
        out_dir = cwd

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        for name, lines in outputs.items():
            dest = out_dir / name
            dest.write_text(format_matrix(lines), encoding="utf-8")
            reloaded = load_binary_matrix(dest, expected_n=len(lines))
            t_val = 9 if name == "w9_33.txt" else int(name.removeprefix("prior").removesuffix(".txt"))
            verify_witness_matrix(reloaded, t_val, expected_n=len(lines), source=str(dest))

    if args.input is None and repo_witness_dir.is_dir():
        verify_repo_witnesses(repo_witness_dir, expected_outputs=outputs)

    print("extend.py verified w8_31.txt, w9_33.txt, and auxiliary witnesses")
    return 0


if __name__ == "__main__":
    sys.exit(main())
