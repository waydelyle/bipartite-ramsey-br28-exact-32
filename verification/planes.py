"""Enumerate putative quotient (16, 6, 2) biplanes and test all GF(2) block signs."""
import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

EXPECTED_CANDIDATES = 70
EXPECTED_COMPLETIONS = 46
EXPECTED_SIGNATURES = {(64, 96): 30, (96, 64): 15, (160, 0): 1}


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


def validate_biplane(blocks):
    _require(isinstance(blocks, (list, tuple)) and len(blocks) == 16, "biplane must have 16 blocks")
    seen = set()
    row_deg = [0] * 16
    for idx, mask in enumerate(blocks):
        _require_int(mask, f"blocks[{idx}]", min_value=0, max_value=(1 << 16) - 1)
        _require(mask.bit_count() == 6, f"block {idx} weight {mask.bit_count()} != 6")
        _require(mask not in seen, f"duplicate block at index {idx}")
        seen.add(mask)
        for r in range(16):
            if (mask >> r) & 1:
                row_deg[r] += 1
    _require(all(d == 6 for d in row_deg), f"row degrees must all equal 6, got {row_deg}")
    for c, d in combinations(range(16), 2):
        common = blocks[c] & blocks[d]
        _require(
            common.bit_count() == 2,
            f"blocks ({c},{d}) intersection {common.bit_count()} != 2",
        )


def signable(blocks, rhs=None):
    # Use variable 16*c+r per incident flag. Constant bit at position zero.
    validate_biplane(blocks)
    if rhs is not None:
        _require(isinstance(rhs, (list, tuple)) and len(rhs) == 120, "rhs must have 120 entries")
        for idx, bit in enumerate(rhs):
            _require_int(bit, f"rhs[{idx}]", min_value=0, max_value=1)

    basis = {}
    eq_idx = 0
    for c, d in combinations(range(16), 2):
        common = blocks[c] & blocks[d]
        const_bit = 1 if rhs is None else rhs[eq_idx]
        eq_idx += 1
        v = const_bit | (common << (1 + 16 * c)) | (common << (1 + 16 * d))
        while v > 1:
            i = v.bit_length()
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
        if v == 1:
            return False
    return True


def biplane_signature(blocks):
    # Hussain-style (C_3 + C_3, C_6) invariant summed over all 16 distinguished rows.
    validate_biplane(blocks)
    total_c3c3 = 0
    for row0 in range(16):
        six = [c for c in range(16) if (blocks[c] >> row0) & 1]
        _require(len(six) == 6, "distinguished row does not have degree 6")
        row_pair = {}
        for r in range(16):
            if r == row0:
                continue
            hit = [k for k in range(6) if (blocks[six[k]] >> r) & 1]
            _require(len(hit) == 2, "row pair incidence != 2")
            row_pair[r] = (hit[0], hit[1])
        for c in range(16):
            if (blocks[c] >> row0) & 1:
                continue
            adj = [[] for _ in range(6)]
            for r in range(16):
                if r != row0 and ((blocks[c] >> r) & 1):
                    u, v = row_pair[r]
                    adj[u].append(v)
                    adj[v].append(u)
            _require(all(len(nbrs) == 2 for nbrs in adj), "Hussain graph is not 2-regular")
            prev = -1
            cur = 0
            length = 0
            while True:
                nxt = adj[cur][1] if adj[cur][0] == prev else adj[cur][0]
                prev = cur
                cur = nxt
                length += 1
                if cur == 0:
                    break
            _require(length in (3, 6), f"unexpected Hussain cycle length {length}")
            if length == 3:
                total_c3c3 += 1
    return (total_c3c3, 160 - total_c3c3)


def synthetic_positive_rhs(blocks):
    validate_biplane(blocks)
    # Assign deterministic nontrivial flag values x_{c, r} in GF(2) for each incident flag.
    flag_val = {}
    var_idx = 0
    for c in range(16):
        for r in range(16):
            if (blocks[c] >> r) & 1:
                flag_val[(c, r)] = (var_idx * 7 + 3) & 1
                var_idx += 1
    _require(var_idx == 96, f"expected 96 flags, got {var_idx}")
    rhs = []
    for c, d in combinations(range(16), 2):
        common = blocks[c] & blocks[d]
        parity = 0
        for r in range(16):
            if (common >> r) & 1:
                parity ^= flag_val[(c, r)] ^ flag_val[(d, r)]
        rhs.append(parity)
    return rhs


def generate_seed_and_candidates():
    pairs = list(combinations(range(6), 2))
    old = [sum(1 << i for i, e in enumerate(pairs) if x in e) | (1 << 15) for x in range(6)]
    new = []
    for edges in combinations(range(15), 6):
        mask = sum(1 << i for i in edges)
        if all((mask & u).bit_count() == 2 for u in old):
            new.append(mask)
    _require(len(new) == EXPECTED_CANDIDATES, f"expected {EXPECTED_CANDIDATES} candidates, got {len(new)}")
    return old, new


def enumerate_completions():
    old, new = generate_seed_and_candidates()
    completions = []

    def visit(part, rest):
        if len(part) == 16:
            validate_biplane(part)
            completions.append(list(part))
            return
        need = 16 - len(part)
        for i, x in enumerate(rest):
            if len(rest) - i < need:
                break
            visit(part + [x], [y for y in rest[i + 1 :] if (x & y).bit_count() == 2])

    visit(old, new)
    return new, completions


def enumerate_and_verify():
    new, completions = enumerate_completions()
    _require(
        len(completions) == EXPECTED_COMPLETIONS,
        f"expected {EXPECTED_COMPLETIONS} completions, got {len(completions)}",
    )
    sigs = Counter()
    signable_count = 0
    for idx, comp in enumerate(completions):
        if idx == 0:
            synth_rhs = synthetic_positive_rhs(comp)
            _require(signable(comp, rhs=synth_rhs), "positive synthetic GF(2) control failed")
        if signable(comp):
            signable_count += 1
            raise ValueError(f"signing survives at completion {idx}")
        sigs[biplane_signature(comp)] += 1
    _require(
        dict(sigs) == EXPECTED_SIGNATURES,
        f"unexpected Hussain signature histogram: {dict(sigs)}",
    )
    _require(signable_count == 0, f"expected 0 signable completions, got {signable_count}")
    return len(new), len(completions), signable_count, dict(sigs)


def load_biplane_matrix(path):
    p = Path(path)
    raw = p.read_bytes()
    _require(len(raw) > 0, f"{p}: empty file")
    _require(b"\x00" not in raw, f"{p}: NUL byte present")
    _require(b"\r" not in raw, f"{p}: CR present (LF only)")
    _require(raw.endswith(b"\n"), f"{p}: missing trailing newline")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{p}: invalid UTF-8") from exc
    lines = text[:-1].split("\n")
    _require(len(lines) == 16, f"{p}: expected 16 rows, got {len(lines)}")
    blocks = [0] * 16
    for r, row in enumerate(lines):
        _require(len(row) == 16, f"{p}: row {r} length {len(row)} != 16")
        for c, ch in enumerate(row):
            _require(ch in ("0", "1"), f"{p}: non-binary char {ch!r} at ({r},{c})")
            if ch == "1":
                blocks[c] |= 1 << r
    validate_biplane(blocks)
    return blocks


def _expect_raises(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"selftest negative control did not fail as expected: {label}")


def run_selftest():
    _, completions = enumerate_completions()
    _require(len(completions) == EXPECTED_COMPLETIONS, "baseline enumeration failed")
    base = completions[0]

    # Positive controls on baseline biplane
    _require(not signable(base), "baseline biplane must be unsignable for all-1s RHS")
    synth_rhs = synthetic_positive_rhs(base)
    _require(signable(base, rhs=synth_rhs), "positive synthetic GF(2) control failed")

    # Negative controls on biplane validation and GF(2) inputs
    _expect_raises(lambda: signable(base[:-1]), "wrong block count (15)")
    _expect_raises(lambda: signable([True] + base[1:]), "bool injection in blocks")
    _expect_raises(lambda: signable([-1] + base[1:]), "negative bitmask")
    _expect_raises(lambda: signable([(1 << 16) | base[0]] + base[1:]), "out-of-range bitmask")
    _expect_raises(lambda: signable([base[0] ^ 1] + base[1:]), "wrong block weight")
    _expect_raises(lambda: signable([base[0]] + base[:-1]), "duplicate block")
    # Swap two bits within two blocks to keep weights 6 while corrupting intersection
    mutated = list(base)
    b0, b1 = mutated[0], mutated[1]
    only0 = (b0 & ~b1).bit_length() - 1
    only1 = (b1 & ~b0).bit_length() - 1
    mutated[0] = b0 ^ (1 << only0) ^ (1 << only1)
    _expect_raises(lambda: signable(mutated), "corrupted pairwise intersection")
    _expect_raises(lambda: signable(base, rhs=synth_rhs[:-1]), "short rhs")
    bad_rhs = list(synth_rhs)
    bad_rhs[0] = 2
    _expect_raises(lambda: signable(base, rhs=bad_rhs), "non-binary rhs entry")
    bad_rhs_bool = list(synth_rhs)
    bad_rhs_bool[0] = True
    _expect_raises(lambda: signable(base, rhs=bad_rhs_bool), "bool rhs entry")
    print("planes.py selftest PASS")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Enumerate and test (16, 6, 2) quotient biplanes.")
    parser.add_argument("--verify-biplane", type=Path, help="Validate a 16x16 binary biplane matrix file.")
    parser.add_argument("--selftest", action="store_true", help="Run built-in negative control suite.")
    args = parser.parse_args(argv)

    if args.selftest:
        run_selftest()
        return 0
    if args.verify_biplane is not None:
        blocks = load_biplane_matrix(args.verify_biplane)
        sig = biplane_signature(blocks)
        _require(sig in EXPECTED_SIGNATURES, f"unexpected biplane signature {sig}")
        _require(signable(blocks, rhs=synthetic_positive_rhs(blocks)), "positive control failed")
        _require(not signable(blocks), f"signing survived for {args.verify_biplane}")
        print(f"verified unsignable biplane {args.verify_biplane} signature={sig}")
        return 0

    cand_count, comp_count, signable_count, _ = enumerate_and_verify()
    print("candidate columns", cand_count, "completions", comp_count, "signable", signable_count)
    return 0


if __name__ == "__main__":
    sys.exit(main())
