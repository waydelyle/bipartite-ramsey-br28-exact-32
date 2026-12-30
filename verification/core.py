"""Reduce the t=8 proof by dropping any unneeded lower bounds.
This uses only the generator's inequalities, independently of the C++ audit.
"""
import argparse
from pathlib import Path
import sys

try:
    import certify as lib
except ImportError:
    from verification import certify as lib

ROOT = Path(__file__).resolve().parent.parent
TARGET = (15, 26, 8, 4)
TARGET_BOUND = 86


def _require(cond, msg):
    if not cond:
        raise ValueError(msg)


def build_core_certificate():
    target_val = lib.fixed(26, 15, 4, 8)
    _require(target_val == TARGET_BOUND, f"expected fixed(26,15,4,8)=={TARGET_BOUND}, got {target_val}")
    full = dict(lib.table)
    claims = {TARGET: TARGET_BOUND}

    def lookup(m, n, a, b):
        if m < a or n < b:
            return 0
        if a == 1:
            return m * (n - b + 1)
        if b == 1:
            return n * (m - a + 1)
        if (m, a) > (n, b):
            return lookup(n, m, b, a)
        return claims.get((m, n, a, b), 0)

    def traced(m, n, a, b):
        k = (m, n, a, b) if (m, a) <= (n, b) else (n, m, b, a)
        if k in full:
            claims[k] = full[k]
        return lookup(m, n, a, b)

    todo = {TARGET}
    done = set()
    while todo:
        k = todo.pop()
        derived = lib.derive(*k, lookup_fn=traced)
        _require(derived >= claims[k], f"traced derivation failed at {k}: {derived} < {claims[k]}")
        done.add(k)
        todo = set(claims) - done

    def valid():
        ordered = sorted(claims, key=lambda k: (sum(k[:2]), k))
        return all(lib.derive(*s, lookup_fn=lookup) >= claims[s] for s in reversed(ordered))

    def shrink(keys):
        if not keys:
            return
        removed = {k: claims.pop(k) for k in keys}
        if valid():
            return
        claims.update(removed)
        if len(keys) > 1:
            mid = len(keys) // 2
            shrink(keys[:mid])
            shrink(keys[mid:])

    shrink(sorted(set(claims) - {TARGET}, key=lambda k: (-sum(k[:2]), k)))
    _require(valid(), "reduced core certificate failed validity check")

    cert_text = lib.format_certificate(claims)
    lib.verify_certificate_text(cert_text, mode="core", source="generated:core.txt")
    return claims, cert_text


def _expect_raises(fn, label):
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"selftest negative control did not fail as expected: {label}")


def run_selftest():
    claims, cert_text = build_core_certificate()
    _require(len(claims) == 200, f"expected 200 core lines, got {len(claims)}")
    verified_claims = lib.verify_certificate_text(cert_text, mode="core", source="selftest:core.txt")
    _require(verified_claims == claims, "returned core certificate text disagrees with returned claims")
    lines = cert_text.splitlines()
    _require(len(lines) == 200, f"expected 200 text lines, got {len(lines)}")

    def mutate_claim(idx, delta):
        mutated = list(lines)
        parts = mutated[idx].split(" ")
        parts[4] = str(int(parts[4]) + delta)
        mutated[idx] = " ".join(parts)
        return "\n".join(mutated) + "\n"

    # Negative controls mirroring clean_audit.cpp plus structural/format corruptions
    _expect_raises(
        lambda: lib.verify_certificate_text(mutate_claim(199, +1), mode="core"),
        "core line 200 claim +1 (86->87)",
    )
    _expect_raises(
        lambda: lib.verify_certificate_text(mutate_claim(99, +1), mode="core"),
        "core line 100 claim +1",
    )
    _expect_raises(
        lambda: lib.verify_certificate_text(mutate_claim(0, +1), mode="core"),
        "core line 1 claim +1",
    )
    _expect_raises(
        lambda: lib.verify_certificate_text(mutate_claim(199, -1), mode="core"),
        "core target weakened (86->85)",
    )
    _expect_raises(
        lambda: lib.verify_certificate_text("\n".join(lines[:-2] + [lines[-1]]) + "\n", mode="core"),
        "dropped required premise line 199",
    )
    _expect_raises(
        lambda: lib.verify_certificate_text("\n".join(reversed(lines)) + "\n", mode="core"),
        "reversed dependency order",
    )
    _expect_raises(
        lambda: lib.verify_certificate_text(cert_text + lines[0] + "\n", mode="core"),
        "duplicate line",
    )
    _expect_raises(
        lambda: lib.verify_certificate_text(cert_text.replace("\n", " extra\n", 1), mode="core"),
        "trailing junk token",
    )
    print("core.py selftest PASS")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Build or verify the compact t=8 core certificate.")
    parser.add_argument("--verify", type=Path, help="Verify an existing core certificate file.")
    parser.add_argument("--output", type=Path, help="Write generated core certificate to this path.")
    parser.add_argument("--selftest", action="store_true", help="Run built-in negative control suite.")
    args = parser.parse_args(argv)

    if args.selftest:
        run_selftest()
        return 0
    if args.verify is not None:
        known = lib.verify_certificate_file(args.verify, mode="core")
        print(f"verified {args.verify} ({len(known)} lines)")
        return 0

    claims, cert_text = build_core_certificate()
    print("compact certificate", len(claims), "lines")

    out_path = args.output
    if out_path is None and Path.cwd().resolve() != ROOT:
        out_path = Path("core.txt")
    if out_path is not None:
        out_path.write_text(cert_text, encoding="utf-8")
        lib.verify_certificate_file(out_path, mode="core")

    cert_dir = ROOT / "certificates"
    if cert_dir.is_dir():
        repo_core = cert_dir / "core.txt"
        _require(repo_core.is_file(), f"missing repository certificate: {repo_core}")
        lib.verify_certificate_file(repo_core, mode="core")
        repo_text = repo_core.read_bytes().decode("utf-8")
        _require(
            repo_text == cert_text,
            f"repository {repo_core} does not match freshly derived core certificate",
        )

    return 0


if __name__ == "__main__":
    sys.exit(main())
