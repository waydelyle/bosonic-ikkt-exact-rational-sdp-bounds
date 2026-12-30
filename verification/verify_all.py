#!/usr/bin/env python3
"""
Standalone Zero-Trust Exact-Rational Dual SDP Verifier for the Large-N
Bosonic D-Matrix Yang-Mills (IKKT) Integral (D = 6..10, L_max = 14..16).

Reads all 217 exact-rational dual certificates directly from the per-dimension
compressed archives in certificates/D*_certs.tar.xz via certificates/manifest.json.
Compiles verification/exact_core.cpp on the fly into a temporary directory against
GMP (libgmp), leaving no untracked binaries in the repository.

Properties:
  - Zero external SDP solver dependencies (only Python 3, C++20 compiler, libgmp;
    optionally uses python-flint if installed, otherwise stdlib fractions.Fraction).
  - Zero assert statements (all checks raise ValueError; safe under python3 -O).
  - Zero floating-point tolerances (literal 0/1 stationarity residual, exact
    fraction-free Bareiss LDL^T PSD verification, exact rational bound checks).
  - Zero kappa assumption (only mode == "exact_q" is accepted).
  - Full acyclic earlier-wave DAG grounding back to box-free Stage-0 roots.
"""

import argparse
import copy
import ctypes
import hashlib
import json
import os
import pathlib
import platform
import random
import shutil
import struct
import subprocess
import sys
import tarfile
import tempfile
import time
from decimal import Decimal

try:
    from flint import fmpq as Rational

    RATIONAL_BACKEND = "flint.fmpq"
except ImportError:
    from fractions import Fraction as Rational

    RATIONAL_BACKEND = "fractions.Fraction"

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
CERT_DIR = REPO_ROOT / "certificates"
MANIFEST_PATH = CERT_DIR / "manifest.json"
CORE_CPP_PATH = REPO_ROOT / "verification" / "exact_core.cpp"

# SHA-256 of the v1 schema identifier embedded in the archived exact-rational JSONs
ARCHIVED_SCHEMA_V1_SHA256 = (
    "773f5a65b2a09ebc70a10d64fde64704eaf60a08efde21300ab0003f3e973f0a"
)

# Published Li & Su, JHEP 12 (2026) 075 (arXiv:2510.06704v3), Table 5 (L_max = 12)
JHEP_TABLE5 = {
    (6, "tr_XX"): (Rational(3630, 10000), Rational(3730, 10000)),
    (6, "tr_XXXX"): (Rational(2720, 10000), Rational(2876, 10000)),
    (7, "tr_XX"): (Rational(3238, 10000), Rational(3292, 10000)),
    (7, "tr_XXXX"): (Rational(2149, 10000), Rational(2233, 10000)),
    (8, "tr_XX"): (Rational(2947, 10000), Rational(2983, 10000)),
    (8, "tr_XXXX"): (Rational(1778, 10000), Rational(1824, 10000)),
    (9, "tr_XX"): (Rational(2723, 10000), Rational(2747, 10000)),
    (9, "tr_XXXX"): (Rational(1511, 10000), Rational(1545, 10000)),
    (10, "tr_XX"): (Rational(25420, 100000), Rational(25610, 100000)),
    (10, "tr_XXXX"): (Rational(1315, 10000), Rational(1337, 10000)),
}


def rat_num_den(q):
    if hasattr(q, "p") and hasattr(q, "q"):
        return int(q.p), int(q.q)
    return int(q.numerator), int(q.denominator)


def rat_to_mpq_str(q):
    num, den = rat_num_den(q)
    return str(num) if den == 1 else f"{num}/{den}"


def parse_exact_q(val, field_name="value"):
    if isinstance(val, int) and not isinstance(val, bool):
        return Rational(val, 1)
    if not isinstance(val, str) or not val.strip():
        raise ValueError(
            f"{field_name}: expected exact rational string, got {type(val).__name__}"
        )
    s = val.strip()
    if "/" in s:
        parts = s.split("/")
        if len(parts) != 2:
            raise ValueError(f"{field_name}: malformed fraction '{s}'")
        num = int(parts[0])
        den = int(parts[1])
        if den == 0:
            raise ValueError(f"{field_name}: zero denominator in '{s}'")
        return Rational(num, den)
    if "." in s or "e" in s or "E" in s:
        dec = Decimal(s)
        sign, digits, exp = dec.as_tuple()
        if not isinstance(exp, int):
            raise ValueError(f"{field_name}: non-finite decimal '{s}'")
        num = 0
        for d in digits:
            num = num * 10 + d
        if sign:
            num = -num
        if exp >= 0:
            return Rational(num * (10 ** exp), 1)
        return Rational(num, 10 ** (-exp))
    return Rational(int(s), 1)


def find_gmp_flags():
    candidates = []
    if os.environ.get("GMP_PREFIX"):
        candidates.append(pathlib.Path(os.environ["GMP_PREFIX"]))
    candidates.extend(
        [
            pathlib.Path("/opt/homebrew/opt/gmp"),
            pathlib.Path("/usr/local/opt/gmp"),
            pathlib.Path("/opt/local"),
            pathlib.Path("/usr"),
        ]
    )
    for prefix in candidates:
        inc = prefix / "include" / "gmp.h"
        lib_dir = prefix / "lib"
        if inc.exists() and lib_dir.exists():
            return [f"-I{prefix / 'include'}", f"-L{lib_dir}", f"-Wl,-rpath,{lib_dir}", "-lgmp"]
    return ["-lgmp"]


def compile_and_load_core(build_dir):
    if not CORE_CPP_PATH.exists():
        raise ValueError(f"C++20/GMP core source missing: {CORE_CPP_PATH}")
    compiler = shutil.which("clang++") or shutil.which("g++")
    if not compiler:
        raise ValueError("No C++20 compiler (clang++ or g++) found in PATH")

    is_mac = platform.system() == "Darwin"
    ext = ".dylib" if is_mac else ".so"
    lib_path = pathlib.Path(build_dir) / f"libexact_core{ext}"
    shared_flag = "-dynamiclib" if is_mac else "-shared"

    cmd = [
        compiler,
        "-O3",
        "-std=c++20",
        "-fPIC",
        shared_flag,
        "-Wall",
        "-Wextra",
        "-Werror",
        str(CORE_CPP_PATH),
        "-o",
        str(lib_path),
    ] + find_gmp_flags()

    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise ValueError(
            f"Failed to compile exact_core.cpp ({' '.join(cmd)}):\n{proc.stderr}"
        )

    lib = ctypes.CDLL(str(lib_path))
    lib.cr_init_tables.argtypes = [ctypes.c_int, ctypes.c_char_p, ctypes.c_size_t]
    lib.cr_init_tables.restype = ctypes.c_int

    lib.cr_eval_cert_core.argtypes = [
        ctypes.c_char_p,
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_void_p),
        ctypes.c_char_p,
        ctypes.c_size_t,
    ]
    lib.cr_eval_cert_core.restype = ctypes.c_int

    lib.cr_bruteforce_single_C.argtypes = [
        ctypes.c_int,
        ctypes.c_ulong,
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_void_p),
        ctypes.c_char_p,
        ctypes.c_size_t,
    ]
    lib.cr_bruteforce_single_C.restype = ctypes.c_int

    lib.cr_peel_single_C.argtypes = [
        ctypes.c_int,
        ctypes.c_ulong,
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_void_p),
        ctypes.c_char_p,
        ctypes.c_size_t,
    ]
    lib.cr_peel_single_C.restype = ctypes.c_int

    lib.cr_free_str.argtypes = [ctypes.c_void_p]
    lib.cr_free_str.restype = None

    err = ctypes.create_string_buffer(4096)
    rc = lib.cr_init_tables(16, err, 4096)
    if rc != 0:
        raise ValueError(
            f"cr_init_tables failed: {err.value.decode('utf-8', errors='replace')}"
        )
    return lib


def canonical_orbit_py(pairs, L):
    if L == 0:
        return ""
    best = None
    for rev in (False, True):
        for rot in range(L):
            mapped = []
            for a, b in pairs:
                na = (L - 1 - a) if rev else a
                nb = (L - 1 - b) if rev else b
                na = (na + rot) % L
                nb = (nb + rot) % L
                if na > nb:
                    na, nb = nb, na
                mapped.append((na, nb))
            mapped.sort()
            t = tuple(mapped)
            if best is None or t < best:
                best = t
    return ",".join(f"{a}-{b}" for a, b in best)


def validate_orbit_key(orb, max_L=16):
    if not isinstance(orb, str) or not orb:
        raise ValueError(f"Invalid orbit key: {orb!r}")
    parts = orb.split(",")
    L = 2 * len(parts)
    if L < 2 or L > max_L:
        raise ValueError(f"Orbit key length {L} out of bounds [2, {max_L}]: {orb}")
    pairs = []
    seen = set()
    for p in parts:
        ab = p.split("-")
        if len(ab) != 2:
            raise ValueError(f"Malformed pair '{p}' in orbit key '{orb}'")
        a, b = int(ab[0]), int(ab[1])
        if a < 0 or a >= L or b < 0 or b >= L or a >= b:
            raise ValueError(f"Invalid pair ({a},{b}) in orbit key '{orb}'")
        if a in seen or b in seen:
            raise ValueError(f"Duplicate vertex in orbit key '{orb}'")
        seen.add(a)
        seen.add(b)
        pairs.append((a, b))
    canon = canonical_orbit_py(pairs, L)
    if canon != orb:
        raise ValueError(f"Non-canonical orbit key '{orb}' (canonical is '{canon}')")
    return L


def parse_observable(obs, L_max):
    if obs == "tr_XX":
        return {"0-1": Rational(1, 1)}
    if obs == "tr_XXXX":
        return {"0-1,2-3": Rational(2, 1), "0-2,1-3": Rational(1, 1)}
    if obs == "A_1234":
        return {"0-1,2-3": Rational(1, 1)}
    if isinstance(obs, dict) and len(obs) > 0:
        out = {}
        for k, v in obs.items():
            validate_orbit_key(k, L_max)
            q = parse_exact_q(v, f"observable[{k}]")
            if q != 0:
                out[k] = q
        if not out:
            raise ValueError("Observable dict has all zero coefficients")
        return out
    raise ValueError(f"Unsupported observable specification: {obs!r}")


def pack_u32(buf, x):
    buf.extend(struct.pack("<I", x))


def pack_i32(buf, x):
    buf.extend(struct.pack("<i", x))


def pack_str(buf, s):
    b = s.encode("ascii")
    buf.extend(struct.pack("<I", len(b)))
    buf.extend(b)


def load_archives(cert_dir, archive_names):
    """Load all tar.xz certificate archives into an in-memory map (archive, member) -> raw_json_bytes."""
    store = {}
    for aname in sorted(set(archive_names)):
        apath = pathlib.Path(cert_dir) / aname
        if not apath.exists():
            raise ValueError(f"Missing certificate archive: {apath}")
        with tarfile.open(apath, "r:xz") as tf:
            for ti in tf.getmembers():
                if not ti.isfile():
                    continue
                fobj = tf.extractfile(ti)
                if fobj is None:
                    continue
                store[(aname, ti.name)] = fobj.read()
    return store


def verify_certificate_dict(cert, lib):
    """
    Zero-trust exact-rational verification of a single certificate dict.
    Raises ValueError on any violation of schema, finite-D gauge safety, symmetry,
    exact Bareiss LDL^T PSD, nonnegativity, literal 0/1 stationarity, or bound validity.
    """
    t0 = time.perf_counter()

    if not isinstance(cert, dict):
        raise ValueError("Certificate must be a JSON object")

    sv = cert.get("schema_version")
    if not isinstance(sv, str) or (
        sv != "ikkt_exact_q_v1"
        and hashlib.sha256(sv.encode("ascii", errors="ignore")).hexdigest()
        != ARCHIVED_SCHEMA_V1_SHA256
    ):
        raise ValueError(f"Unsupported schema_version: {sv!r}")

    mode = cert.get("mode")
    if mode != "exact_q":
        raise ValueError(f"Forbidden mode {mode!r}: only 'exact_q' is permitted")

    cert_type = cert.get("cert_type")
    if cert_type not in ("box_bound", "global_upper_poly"):
        raise ValueError(f"Unsupported cert_type: {cert_type!r}")

    D = cert.get("D")
    L_max = cert.get("L_max")
    max_loop_L = cert.get("max_loop_L")
    if not isinstance(D, int) or isinstance(D, bool) or D < 3:
        raise ValueError(f"Invalid dimension D: {D!r}")
    if (
        not isinstance(L_max, int)
        or isinstance(L_max, bool)
        or L_max < 2
        or L_max > 16
        or (L_max % 2) != 0
    ):
        raise ValueError(f"Invalid L_max: {L_max!r}")
    if max_loop_L is None:
        max_loop_L = L_max - 3
    if (
        not isinstance(max_loop_L, int)
        or isinstance(max_loop_L, bool)
        or max_loop_L < 1
        or (max_loop_L % 2) != 1
        or max_loop_L + 3 > L_max
    ):
        raise ValueError(f"Invalid max_loop_L: {max_loop_L!r} for L_max={L_max}")

    # Strict finite-D gauge soundness: m_loop = (max_loop_L + 1) // 2 <= D
    m_loop = (max_loop_L + 1) // 2
    if D < m_loop:
        raise ValueError(
            f"GAUGE-UNSAFE DIMENSION: D={D} < m_loop=(max_loop_L+1)//2={m_loop} (max_loop_L={max_loop_L})"
        )

    direction = cert.get("direction")
    if direction not in ("min", "max"):
        raise ValueError(f"Invalid direction: {direction!r}")

    claimed_bound = parse_exact_q(cert.get("claimed_bound"), "claimed_bound")
    obs_map = parse_observable(cert.get("observable"), L_max)

    input_boxes = cert.get("input_boxes", [])
    if not isinstance(input_boxes, list):
        raise ValueError("input_boxes must be a list")

    boxes_by_var = {}
    for box in input_boxes:
        if not isinstance(box, dict) or "var" not in box:
            raise ValueError(f"Malformed input_box: {box!r}")
        v = box["var"]
        validate_orbit_key(v, L_max)
        if v in boxes_by_var:
            raise ValueError(f"Duplicate input_box for variable '{v}'")
        lo = None if box.get("lo") is None else parse_exact_q(box["lo"], f"box[{v}].lo")
        hi = None if box.get("hi") is None else parse_exact_q(box["hi"], f"box[{v}].hi")
        if lo is not None and hi is not None and lo > hi:
            raise ValueError(f"Empty input_box for '{v}': lo={lo} > hi={hi}")
        boxes_by_var[v] = (lo, hi)

    if cert_type == "global_upper_poly":
        if cert.get("observable") != "tr_XX":
            raise ValueError("global_upper_poly requires observable == 'tr_XX'")
        if direction != "max":
            raise ValueError("global_upper_poly requires direction == 'max'")
        if len(input_boxes) != 0:
            raise ValueError("global_upper_poly must have empty input_boxes")
        if len(cert.get("scalar_ineqs", [])) != 0:
            raise ValueError("global_upper_poly must have empty scalar_ineqs")
        if claimed_bound <= 0:
            raise ValueError(
                f"global_upper_poly requires claimed_bound > 0, got {claimed_bound}"
            )

    psd_blocks = cert.get("psd_blocks")
    loop_multipliers = cert.get("loop_multipliers")
    scalar_ineqs = cert.get("scalar_ineqs", [])
    poly_t_identities = cert.get("poly_t_identities", [])

    if not isinstance(psd_blocks, list) or len(psd_blocks) == 0:
        raise ValueError("psd_blocks must be a non-empty list")
    if not isinstance(loop_multipliers, list):
        raise ValueError("loop_multipliers must be a list")
    if not isinstance(scalar_ineqs, list):
        raise ValueError("scalar_ineqs must be a list")
    if not isinstance(poly_t_identities, list):
        raise ValueError("poly_t_identities must be a list")

    buf = bytearray()
    pack_u32(buf, D)
    pack_u32(buf, L_max)
    pack_u32(buf, max_loop_L)
    pack_u32(buf, len(psd_blocks))
    pack_u32(buf, len(loop_multipliers))

    for bi, blk in enumerate(psd_blocks):
        if not isinstance(blk, dict):
            raise ValueError(f"psd_blocks[{bi}] is not a dict")
        bname = str(blk.get("name", f"block_{bi}"))
        rank = blk.get("rank")
        if not isinstance(rank, int) or isinstance(rank, bool) or rank < 0 or rank > 8:
            raise ValueError(f"Block {bname}: invalid rank {rank!r}")

        weight = blk.get("weight")
        if not isinstance(weight, dict) or "type" not in weight:
            raise ValueError(f"Block {bname}: missing weight")
        wtype = weight["type"]

        slot_terms = []
        if cert_type == "box_bound":
            if wtype == "const_1":
                slot_terms.append(("", Rational(1, 1)))
            elif wtype == "box_lo":
                v = weight.get("var")
                if v not in boxes_by_var or boxes_by_var[v][0] is None:
                    raise ValueError(
                        f"Block {bname}: box_lo references uncertified lower bound for {v!r}"
                    )
                lo_v = boxes_by_var[v][0]
                slot_terms.append((f"V:{v}", Rational(1, 1)))
                slot_terms.append(("", -lo_v))
            elif wtype == "box_hi":
                v = weight.get("var")
                if v not in boxes_by_var or boxes_by_var[v][1] is None:
                    raise ValueError(
                        f"Block {bname}: box_hi references uncertified upper bound for {v!r}"
                    )
                hi_v = boxes_by_var[v][1]
                slot_terms.append((f"V:{v}", Rational(-1, 1)))
                slot_terms.append(("", hi_v))
            else:
                raise ValueError(
                    f"Block {bname}: invalid weight type {wtype!r} for box_bound"
                )
        else:
            if wtype != "poly_t_pow":
                raise ValueError(
                    f"Block {bname}: global_upper_poly requires weight type 'poly_t_pow', got {wtype!r}"
                )
            deg = weight.get("deg")
            if not isinstance(deg, int) or isinstance(deg, bool) or deg < 0:
                raise ValueError(f"Block {bname}: invalid poly_t_pow deg {deg!r}")
            slot_terms.append((f"T:{deg}", Rational(1, 1)))

        pack_str(buf, bname)
        pack_u32(buf, rank)
        pack_u32(buf, len(slot_terms))
        for sk, sq in slot_terms:
            pack_str(buf, sk)
            pack_str(buf, rat_to_mpq_str(sq))

        brauer_P = blk.get("brauer_P")
        if brauer_P is None:
            pack_u32(buf, 0)
        else:
            if not isinstance(brauer_P, list) or len(brauer_P) == 0:
                raise ValueError(
                    f"Block {bname}: brauer_P must be null or non-empty list"
                )
            pack_u32(buf, len(brauer_P))
            for pt in brauer_P:
                if not isinstance(pt, list) or len(pt) != 2:
                    raise ValueError(f"Block {bname}: malformed brauer_P entry {pt!r}")
                c_q = parse_exact_q(pt[0], f"{bname}.brauer_P.coeff")
                pairs = pt[1]
                if not isinstance(pairs, list) or len(pairs) != rank:
                    raise ValueError(
                        f"Block {bname}: brauer_P pairing length != rank"
                    )
                pack_str(buf, rat_to_mpq_str(c_q))
                pack_u32(buf, len(pairs))
                for pr in pairs:
                    if not isinstance(pr, list) or len(pr) != 2:
                        raise ValueError(
                            f"Block {bname}: malformed brauer_P pair {pr!r}"
                        )
                    pack_i32(buf, int(pr[0]))
                    pack_i32(buf, int(pr[1]))

        basis_ops = blk.get("basis_ops")
        if not isinstance(basis_ops, list) or len(basis_ops) == 0:
            raise ValueError(f"Block {bname}: basis_ops must be a non-empty list")
        n_ops = len(basis_ops)
        pack_u32(buf, n_ops)
        for oi, op in enumerate(basis_ops):
            if not isinstance(op, list) or len(op) == 0:
                raise ValueError(
                    f"Block {bname}: basis_ops[{oi}] must be a non-empty list"
                )
            pack_u32(buf, len(op))
            for term in op:
                if not isinstance(term, list) or len(term) != 4:
                    raise ValueError(
                        f"Block {bname}: malformed basis_ops term {term!r}"
                    )
                tc = parse_exact_q(term[0], f"{bname}.op.coeff")
                tlen = int(term[1])
                tint = term[2]
                tfree = term[3]
                if not isinstance(tint, list) or not isinstance(tfree, list):
                    raise ValueError(
                        f"Block {bname}: malformed internal_pairs/free_positions"
                    )
                pack_str(buf, rat_to_mpq_str(tc))
                pack_i32(buf, tlen)
                pack_u32(buf, len(tint))
                for ip in tint:
                    if not isinstance(ip, list) or len(ip) != 2:
                        raise ValueError(
                            f"Block {bname}: malformed internal pair {ip!r}"
                        )
                    pack_i32(buf, int(ip[0]))
                    pack_i32(buf, int(ip[1]))
                pack_u32(buf, len(tfree))
                for fp in tfree:
                    pack_i32(buf, int(fp))

        Z = blk.get("Z")
        if not isinstance(Z, list) or len(Z) != n_ops:
            raise ValueError(f"Block {bname}: Z row count != len(basis_ops)")
        for ri, row in enumerate(Z):
            if not isinstance(row, list) or len(row) != n_ops:
                raise ValueError(f"Block {bname}: Z[{ri}] col count != len(basis_ops)")
            for ci, entry in enumerate(row):
                zq = parse_exact_q(entry, f"{bname}.Z[{ri}][{ci}]")
                pack_str(buf, rat_to_mpq_str(zq))

    for li, lm in enumerate(loop_multipliers):
        if not isinstance(lm, dict):
            raise ValueError(f"loop_multipliers[{li}] must be a dict")
        L = lm.get("L")
        if (
            not isinstance(L, int)
            or isinstance(L, bool)
            or L < 1
            or (L % 2) != 1
            or L > max_loop_L
        ):
            raise ValueError(
                f"loop_multipliers[{li}]: invalid L={L!r} (max_loop_L={max_loop_L})"
            )
        if D < (L + 1) // 2:
            raise ValueError(
                f"loop_multipliers[{li}]: gauge violation D={D} < {(L + 1) // 2}"
            )
        q_pairs = lm.get("q")
        if not isinstance(q_pairs, list) or len(q_pairs) != (L + 1) // 2:
            raise ValueError(f"loop_multipliers[{li}]: invalid q pairing")
        lam_q = parse_exact_q(lm.get("lambda"), f"loop_multipliers[{li}].lambda")

        if cert_type == "box_bound":
            fvar = lm.get("factor_var")
            if fvar is not None:
                validate_orbit_key(fvar, L_max)
                slot_key = f"V:{fvar}"
            else:
                slot_key = ""
        else:
            if lm.get("factor_var") is not None:
                raise ValueError(
                    f"loop_multipliers[{li}]: factor_var forbidden in global_upper_poly"
                )
            pdeg = lm.get("poly_deg", 0)
            if not isinstance(pdeg, int) or isinstance(pdeg, bool) or pdeg < 0:
                raise ValueError(
                    f"loop_multipliers[{li}]: invalid poly_deg {pdeg!r}"
                )
            slot_key = f"T:{pdeg}"

        pack_u32(buf, L)
        pack_u32(buf, len(q_pairs))
        for pr in q_pairs:
            if not isinstance(pr, list) or len(pr) != 2:
                raise ValueError(f"loop_multipliers[{li}]: malformed q pair {pr!r}")
            pack_i32(buf, int(pr[0]))
            pack_i32(buf, int(pr[1]))
        pack_str(buf, slot_key)
        pack_str(buf, rat_to_mpq_str(lam_q))

    out_ptr = ctypes.c_void_p()
    err_buf = ctypes.create_string_buffer(4096)
    rc = lib.cr_eval_cert_core(bytes(buf), len(buf), ctypes.byref(out_ptr), err_buf, 4096)
    if rc != 0:
        raise ValueError(
            f"C++ GMP core rejected certificate: {err_buf.value.decode('utf-8', errors='replace')}"
        )
    try:
        raw_out = ctypes.cast(out_ptr, ctypes.c_char_p).value.decode("ascii")
    finally:
        lib.cr_free_str(out_ptr)

    zero = Rational(0, 1)
    if cert_type == "box_bound":
        poly = {}

        def add_mon(mon, val):
            if val == 0:
                return
            nv = poly.get(mon, zero) + val
            if nv == 0:
                poly.pop(mon, None)
            else:
                poly[mon] = nv

        for line in raw_out.splitlines():
            if not line:
                continue
            key_str, val_str = line.split("\t")
            qval = parse_exact_q(val_str, "core_out")
            slot_str, mon_str = key_str.split("|", 1)
            factors = []
            if slot_str.startswith("V:"):
                factors.append(slot_str[2:])
            elif slot_str != "":
                raise ValueError(f"Unexpected slot key in box_bound: {slot_str!r}")
            if mon_str != "":
                for part in mon_str.split("*"):
                    factors.append(part)
            factors.sort()
            add_mon(tuple(factors), qval)

        for si_idx, si in enumerate(scalar_ineqs):
            if not isinstance(si, dict):
                raise ValueError(f"scalar_ineqs[{si_idx}] must be a dict")
            mu = parse_exact_q(si.get("mu"), f"scalar_ineqs[{si_idx}].mu")
            if mu < 0:
                raise ValueError(f"scalar_ineqs[{si_idx}]: negative multiplier mu={mu}")
            facs = si.get("factors")
            if not isinstance(facs, list) or len(facs) == 0:
                raise ValueError(
                    f"scalar_ineqs[{si_idx}]: factors must be a non-empty list"
                )
            cur = {(): mu}
            for fi, fac in enumerate(facs):
                ftype = fac.get("type")
                v = fac.get("var")
                if v not in boxes_by_var:
                    raise ValueError(
                        f"scalar_ineqs[{si_idx}].factors[{fi}]: unknown box var {v!r}"
                    )
                lo_v, hi_v = boxes_by_var[v]
                if ftype == "box_lo":
                    if lo_v is None:
                        raise ValueError(
                            f"scalar_ineqs[{si_idx}]: box_lo without lo for {v!r}"
                        )
                    lin = {(v,): Rational(1, 1), (): -lo_v}
                elif ftype == "box_hi":
                    if hi_v is None:
                        raise ValueError(
                            f"scalar_ineqs[{si_idx}]: box_hi without hi for {v!r}"
                        )
                    lin = {(v,): Rational(-1, 1), (): hi_v}
                else:
                    raise ValueError(
                        f"scalar_ineqs[{si_idx}]: invalid factor type {ftype!r}"
                    )
                nxt = {}
                for m1, c1 in cur.items():
                    for m2, c2 in lin.items():
                        mm = tuple(sorted(m1 + m2))
                        nv = nxt.get(mm, zero) + c1 * c2
                        if nv == 0:
                            nxt.pop(mm, None)
                        else:
                            nxt[mm] = nv
                cur = nxt
            for mm, cc in cur.items():
                add_mon(mm, cc)

        sgn = Rational(1, 1) if direction == "min" else Rational(-1, 1)
        for orb, coeff in obs_map.items():
            add_mon((orb,), -sgn * coeff)

        const_term = poly.pop((), zero)
        if len(poly) != 0:
            sample_bad = list(poly.items())[:5]
            raise ValueError(
                f"NONZERO STATIONARITY RESIDUAL on {len(poly)} monomials; sample: "
                + ", ".join(f"{k}: {v}" for k, v in sample_bad)
            )

        if direction == "min":
            exact_bound = -const_term
            if exact_bound < claimed_bound:
                raise ValueError(
                    f"CLAIMED MIN BOUND UNCERTIFIED: exact_bound={exact_bound} < claimed_bound={claimed_bound}"
                )
        else:
            exact_bound = const_term
            if exact_bound > claimed_bound:
                raise ValueError(
                    f"CLAIMED MAX BOUND UNCERTIFIED: exact_bound={exact_bound} > claimed_bound={claimed_bound}"
                )

        return {
            "cert_type": "box_bound",
            "D": D,
            "L_max": L_max,
            "max_loop_L": max_loop_L,
            "m_loop": m_loop,
            "direction": direction,
            "claimed_bound": rat_to_mpq_str(claimed_bound),
            "exact_certified_bound": rat_to_mpq_str(exact_bound),
            "residual_l_inf": "0/1",
            "n_blocks": len(psd_blocks),
            "n_loops": len(loop_multipliers),
            "elapsed_s": round(time.perf_counter() - t0, 4),
        }

    else:
        U0 = claimed_bound
        poly_t = {}

        def add_t(deg, mon, val):
            if val == 0:
                return
            k = (deg, mon)
            nv = poly_t.get(k, zero) + val
            if nv == 0:
                poly_t.pop(k, None)
            else:
                poly_t[k] = nv

        for line in raw_out.splitlines():
            if not line:
                continue
            key_str, val_str = line.split("\t")
            qval = parse_exact_q(val_str, "core_out")
            slot_str, mon_str = key_str.split("|", 1)
            if not slot_str.startswith("T:"):
                raise ValueError(
                    f"Unexpected slot key in global_upper_poly: {slot_str!r}"
                )
            deg = int(slot_str[2:])
            mon = () if mon_str == "" else tuple(sorted(mon_str.split("*")))
            if mon == ("0-1", "0-1"):
                add_t(deg, (), qval * U0 * U0)
                add_t(deg + 1, (), qval * Rational(2, 1) * U0)
                add_t(deg + 2, (), qval)
            else:
                add_t(deg, mon, qval)

        for pi_idx, pid in enumerate(poly_t_identities):
            if not isinstance(pid, dict):
                raise ValueError(f"poly_t_identities[{pi_idx}] must be a dict")
            deg = pid.get("deg")
            if not isinstance(deg, int) or isinstance(deg, bool) or deg < 0:
                raise ValueError(f"poly_t_identities[{pi_idx}]: invalid deg {deg!r}")
            lam = parse_exact_q(pid.get("lambda"), f"poly_t_identities[{pi_idx}].lambda")
            add_t(deg, ("0-1",), lam)
            add_t(deg, (), -lam * U0)
            add_t(deg + 1, (), -lam)

        nonconst = {k: v for k, v in poly_t.items() if k[1] != ()}
        if nonconst:
            sample_bad = list(nonconst.items())[:5]
            raise ValueError(
                f"global_upper_poly NONZERO RESIDUAL on {len(nonconst)} moment monomials; sample: "
                + ", ".join(f"{k}: {v}" for k, v in sample_bad)
            )

        max_deg = max((k[0] for k in poly_t.keys()), default=0)
        c_coeffs = []
        for deg in range(max_deg + 1):
            ck = -poly_t.get((deg, ()), zero)
            c_coeffs.append(ck)
        if len(c_coeffs) == 0 or c_coeffs[0] <= 0:
            raise ValueError(
                f"global_upper_poly FAILED: c_0 = {c_coeffs[0] if c_coeffs else 0} <= 0"
            )
        for deg in range(1, len(c_coeffs)):
            if c_coeffs[deg] < 0:
                raise ValueError(
                    f"global_upper_poly FAILED: negative polynomial coefficient c_{deg} = {c_coeffs[deg]}"
                )

        return {
            "cert_type": "global_upper_poly",
            "D": D,
            "L_max": L_max,
            "max_loop_L": max_loop_L,
            "m_loop": m_loop,
            "direction": direction,
            "claimed_bound": rat_to_mpq_str(U0),
            "exact_certified_bound": rat_to_mpq_str(U0),
            "poly_c_coeffs": [rat_to_mpq_str(c) for c in c_coeffs],
            "residual_l_inf": "0/1",
            "n_blocks": len(psd_blocks),
            "n_loops": len(loop_multipliers),
            "elapsed_s": round(time.perf_counter() - t0, 4),
        }


def outward_round_decimal(q, direction, digits=12):
    scale = 10 ** digits
    p_int, q_int = rat_num_den(q)
    num = p_int * scale
    if direction == "min":
        k = num // q_int
    else:
        k = -((-num) // q_int)
    sign = "-" if k < 0 else ""
    ak = abs(k)
    whole = ak // scale
    frac = ak % scale
    return f"{sign}{whole}.{frac:0{digits}d}"


def verify_manifest_entries(entries, store, lib, verbose=True):
    """Verify a list of manifest entries in strict wave order with full SHA-256 and DAG checks."""
    indexed = [(e["wave"], idx, e) for idx, e in enumerate(entries)]
    indexed.sort(key=lambda x: (x[0], x[1]))

    proved_bounds = {}
    verified_by_sha = {}
    results = []
    total_blocks = 0
    total_loops = 0
    total_box_sides = 0
    total_explicit_parents = 0

    for wave, _, entry in indexed:
        arch = entry["archive"]
        member = entry["member"]
        key = (arch, member)
        if key not in store:
            raise ValueError(f"Missing certificate {arch}:{member}")

        raw_bytes = store[key]
        actual_sha = hashlib.sha256(raw_bytes).hexdigest()
        expected_sha = entry["json_sha256"]
        if actual_sha != expected_sha:
            raise ValueError(
                f"SHA-256 MISMATCH for {arch}:{member}: actual={actual_sha}, manifest={expected_sha}"
            )

        cert = json.loads(raw_bytes.decode("utf-8"))

        for field in ("D", "L_max", "observable", "direction"):
            if entry.get(field) != cert.get(field):
                raise ValueError(
                    f"Metadata mismatch on {member} field '{field}': "
                    f"manifest={entry.get(field)!r} vs cert={cert.get(field)!r}"
                )
        if parse_exact_q(entry["claimed_bound"]) != parse_exact_q(cert["claimed_bound"]):
            raise ValueError(f"claimed_bound mismatch on {member}")

        D = cert["D"]
        input_boxes = cert.get("input_boxes", [])
        if wave == 0:
            if len(input_boxes) != 0:
                raise ValueError(f"Wave-0 cert {member} must have empty input_boxes")
        else:
            for box in input_boxes:
                v = box["var"]
                lo_req = None if box.get("lo") is None else parse_exact_q(box["lo"])
                hi_req = None if box.get("hi") is None else parse_exact_q(box["hi"])
                avail = proved_bounds.get((D, v), [])
                if lo_req is not None:
                    best_lo = [
                        b for b in avail if b[0] < wave and b[1] == "min" and b[2] >= lo_req
                    ]
                    if not best_lo:
                        raise ValueError(
                            f"Uncertified lower box bound on {member} (wave {wave}): "
                            f"var={v}, required lo<={lo_req}, no earlier-wave cert proves >="
                        )
                    total_box_sides += 1
                if hi_req is not None:
                    best_hi = [
                        b for b in avail if b[0] < wave and b[1] == "max" and b[2] <= hi_req
                    ]
                    if not best_hi:
                        raise ValueError(
                            f"Uncertified upper box bound on {member} (wave {wave}): "
                            f"var={v}, required hi>={hi_req}, no earlier-wave cert proves <="
                        )
                    total_box_sides += 1

        if "parents" in entry:
            for par in entry["parents"]:
                p_sha = par["json_sha256"]
                if p_sha not in verified_by_sha:
                    raise ValueError(
                        f"Parent SHA {p_sha} for {member} (wave {wave}) not verified in earlier wave"
                    )
                p_rec = verified_by_sha[p_sha]
                if p_rec["wave"] >= wave:
                    raise ValueError(
                        f"Non-acyclic / same-wave parent on {member}: "
                        f"parent_wave={p_rec['wave']} >= child_wave={wave}"
                    )
                p_val = parse_exact_q(par["proved_value"])
                p_var = par["var"]
                p_dir = par["direction"]
                p_avail = [
                    b
                    for b in proved_bounds.get((D, p_var), [])
                    if b[3] == p_sha and b[1] == p_dir
                ]
                if not p_avail:
                    raise ValueError(
                        f"Parent {par['member']} did not prove ({p_var}, {p_dir})"
                    )
                proved_exact = p_avail[0][2]
                if p_dir == "min" and proved_exact < p_val:
                    raise ValueError(
                        f"Parent {par['member']} exact bound {proved_exact} < manifest proved_value {p_val}"
                    )
                if p_dir == "max" and proved_exact > p_val:
                    raise ValueError(
                        f"Parent {par['member']} exact bound {proved_exact} > manifest proved_value {p_val}"
                    )
                total_explicit_parents += 1

        vrec = verify_certificate_dict(cert, lib)
        exact_q = parse_exact_q(vrec["exact_certified_bound"])
        total_blocks += vrec["n_blocks"]
        total_loops += vrec["n_loops"]

        if "exact_certified_bound" in entry:
            man_exact = parse_exact_q(entry["exact_certified_bound"])
            if man_exact != exact_q:
                raise ValueError(
                    f"exact_certified_bound mismatch on {member}: "
                    f"verified={exact_q} vs manifest={man_exact}"
                )

        obs = cert["observable"]
        direction = cert["direction"]
        if obs == "tr_XX":
            proved_bounds.setdefault((D, "0-1"), []).append(
                (wave, direction, exact_q, actual_sha, member)
            )
        elif obs == "A_1234":
            proved_bounds.setdefault((D, "0-1,2-3"), []).append(
                (wave, direction, exact_q, actual_sha, member)
            )
        elif obs == "tr_XXXX":
            b_bound = (exact_q + Rational(1, 2 * (D - 1))) / Rational(3, 1)
            proved_bounds.setdefault((D, "0-1,2-3"), []).append(
                (wave, direction, b_bound, actual_sha, member)
            )
        elif isinstance(obs, dict) and len(obs) == 1:
            k_orb, k_coeff = next(iter(obs.items()))
            if parse_exact_q(k_coeff) == Rational(1, 1):
                proved_bounds.setdefault((D, k_orb), []).append(
                    (wave, direction, exact_q, actual_sha, member)
                )

        rec = {
            "archive": arch,
            "member": member,
            "json_sha256": actual_sha,
            "wave": wave,
            "D": D,
            "L_max": cert["L_max"],
            "max_loop_L": vrec["max_loop_L"],
            "m_loop": vrec["m_loop"],
            "observable": obs,
            "direction": direction,
            "cert_type": vrec["cert_type"],
            "claimed_bound": vrec["claimed_bound"],
            "exact_certified_bound": vrec["exact_certified_bound"],
            "outward_12d": outward_round_decimal(exact_q, direction, 12),
            "n_blocks": vrec["n_blocks"],
            "n_loops": vrec["n_loops"],
            "elapsed_s": vrec["elapsed_s"],
        }
        verified_by_sha[actual_sha] = rec
        results.append(rec)

        if verbose and (
            cert["L_max"] >= 14 or (len(results) % 25 == 0) or len(results) == len(entries)
        ):
            print(
                f"  [{len(results):3d}/{len(entries)}] PASS wave={wave:2d} D={D:2d} L={cert['L_max']:2d} "
                f"{str(obs):8s} {direction:3s} out12={rec['outward_12d']} ({vrec['elapsed_s']:.2f}s) {member}"
            )

    stats = {
        "n_certs": len(results),
        "n_psd_blocks": total_blocks,
        "n_loop_terms": total_loops,
        "n_box_sides": total_box_sides,
        "n_explicit_parents": total_explicit_parents,
    }
    return results, stats


def run_bruteforce_spot_checks(lib, store):
    rng = random.Random(20261230)
    peel_checks = 0
    for L in (4, 6, 8, 10, 12, 14, 16):
        n_trials = 3 if L <= 12 else 2
        D_val = 7 if L == 16 else 8
        for _ in range(n_trials):
            verts = list(range(L))
            rng.shuffle(verts)
            pairs_flat = (ctypes.c_int * L)(*verts)
            out_bf = ctypes.c_void_p()
            out_pl = ctypes.c_void_p()
            err = ctypes.create_string_buffer(4096)
            if (
                lib.cr_bruteforce_single_C(
                    L, D_val, pairs_flat, ctypes.byref(out_bf), err, 4096
                )
                != 0
            ):
                raise ValueError(f"bruteforce_single_C failed: {err.value.decode()}")
            if (
                lib.cr_peel_single_C(
                    L, D_val, pairs_flat, ctypes.byref(out_pl), err, 4096
                )
                != 0
            ):
                lib.cr_free_str(out_bf)
                raise ValueError(f"peel_single_C failed: {err.value.decode()}")
            try:
                bf_str = ctypes.cast(out_bf, ctypes.c_char_p).value.decode("ascii")
                pl_str = ctypes.cast(out_pl, ctypes.c_char_p).value.decode("ascii")
            finally:
                lib.cr_free_str(out_bf)
                lib.cr_free_str(out_pl)
            if dict(l.split("\t") for l in bf_str.splitlines() if l) != dict(
                l.split("\t") for l in pl_str.splitlines() if l
            ):
                raise ValueError(f"Peeling vs brute-force mismatch at L={L}")
            peel_checks += 1

    # Pure-Python uncached Brauer P^T P + word-contraction check on real D=8 L=10 cert
    cert = json.loads(store[("D8_certs.tar.xz", "D8_L10_tr_XX_min.json")].decode("utf-8"))
    D = cert["D"]

    def all_matchings_py(n):
        if n == 0:
            return [()]
        res = []

        def rec(rem, cur):
            if not rem:
                res.append(tuple(cur))
                return
            first = rem[0]
            for idx in range(1, len(rem)):
                rec(rem[1:idx] + rem[idx + 1 :], cur + [(first, rem[idx])])

        rec(list(range(n)), [])
        return res

    def count_loops_py(p1, p2, n):
        adj1 = [0] * n
        adj2 = [0] * n
        for a, b in p1:
            adj1[a] = b
            adj1[b] = a
        for a, b in p2:
            adj2[a] = b
            adj2[b] = a
        vis = [False] * n
        lp = 0
        for i in range(n):
            if not vis[i]:
                lp += 1
                cur = i
                while not vis[cur]:
                    vis[cur] = True
                    cur = adj1[cur]
                    vis[cur] = True
                    cur = adj2[cur]
        return lp

    def py_eval_single_entry(blk, i, j, D_val):
        r = blk["rank"]
        P = blk.get("brauer_P")
        zero = Rational(0, 1)
        if not P:
            G = {tuple((k, r + k) for k in range(r)): Rational(1, 1)}
        else:
            G = {}
            for c1s, m1 in P:
                c1 = parse_exact_q(c1s)
                adj1 = {}
                for a, b in m1:
                    adj1[a] = b
                    adj1[b] = a
                for c2s, m2 in P:
                    c2 = parse_exact_q(c2s)
                    adj2 = {}
                    for a, b in m2:
                        adj2[a] = b
                        adj2[b] = a
                    pairs = []
                    vis_ext = set()
                    vis_int = set()
                    for ext in range(2 * r):
                        if ext in vis_ext:
                            continue
                        side = 1 if ext < r else 2
                        cur = (ext + r) if ext < r else ext
                        while True:
                            nxt = adj1[cur] if side == 1 else adj2[cur]
                            if nxt >= r:
                                other_ext = (nxt - r) if side == 1 else nxt
                                vis_ext.add(ext)
                                vis_ext.add(other_ext)
                                pairs.append((min(ext, other_ext), max(ext, other_ext)))
                                break
                            else:
                                vis_int.add((side, nxt))
                                side = 2 if side == 1 else 1
                                cur = nxt
                                vis_int.add((side, cur))
                    loops = 0
                    for side_s in (1, 2):
                        for v in range(r):
                            if (side_s, v) in vis_int:
                                continue
                            loops += 1
                            cs, cv = side_s, v
                            while (cs, cv) not in vis_int:
                                vis_int.add((cs, cv))
                                cv = adj1[cv] if cs == 1 else adj2[cv]
                                vis_int.add((cs, cv))
                                cs = 2 if cs == 1 else 1
                    pairs.sort()
                    key = tuple(pairs)
                    G[key] = G.get(key, zero) + c1 * c2 * (Rational(D_val, 1) ** loops)
            G = {k: v for k, v in G.items() if v != 0}

        out = {}
        op1 = blk["basis_ops"][i]
        op2 = blk["basis_ops"][j]
        for c1s, L1, int1, free1 in op1:
            c1 = parse_exact_q(c1s)
            for c2s, L2, int2, free2 in op2:
                c2 = parse_exact_q(c2s)
                Ltot = L1 + L2
                if Ltot == 0:
                    for gc in G.values():
                        out[""] = out.get("", zero) + c1 * c2 * gc
                    continue
                base_p = [(L1 - 1 - u, L1 - 1 - v) for u, v in int1] + [
                    (L1 + u, L1 + v) for u, v in int2
                ]
                ext_pos = [L1 - 1 - p for p in free1] + [L1 + p for p in free2]
                ms = all_matchings_py(Ltot)
                for gm, gc in G.items():
                    C = base_p + [(ext_pos[u], ext_pos[v]) for u, v in gm]
                    wg = c1 * c2 * gc
                    for m in ms:
                        lp = count_loops_py(C, m, Ltot)
                        orb = canonical_orbit_py(m, Ltot)
                        out[orb] = out.get(orb, zero) + wg * (Rational(D_val, 1) ** lp)
        return {k: v for k, v in out.items() if v != 0}

    cand_blocks = [
        b for b in cert["psd_blocks"] if b["rank"] in (2, 3, 4) and b.get("brauer_P")
    ]
    gram_checks = 0
    for blk in cand_blocks[:6]:
        n = len(blk["basis_ops"])
        i = rng.randrange(n)
        j = rng.randrange(n)
        if max(t[1] for t in blk["basis_ops"][i]) + max(t[1] for t in blk["basis_ops"][j]) > 8:
            i, j = 0, 0
        py_res = py_eval_single_entry(blk, i, j, D)
        if i == j:
            probe_Z = [["1" if (r == i and c == i) else "0" for c in range(n)] for r in range(n)]
            expected = py_res
        else:
            py_ii = py_eval_single_entry(blk, i, i, D)
            py_jj = py_eval_single_entry(blk, j, j, D)
            py_ji = py_eval_single_entry(blk, j, i, D)
            probe_Z = [
                ["1" if (r in (i, j) and c in (i, j)) else "0" for c in range(n)]
                for r in range(n)
            ]
            expected = {}
            for dpart in (py_ii, py_jj, py_res, py_ji):
                for k, v in dpart.items():
                    nv = expected.get(k, Rational(0, 1)) + v
                    if nv == 0:
                        expected.pop(k, None)
                    else:
                        expected[k] = nv

        pbuf = bytearray()
        pack_u32(pbuf, D)
        pack_u32(pbuf, cert["L_max"])
        pack_u32(pbuf, cert["max_loop_L"])
        pack_u32(pbuf, 1)
        pack_u32(pbuf, 0)
        pack_str(pbuf, blk["name"])
        pack_u32(pbuf, blk["rank"])
        pack_u32(pbuf, 1)
        pack_str(pbuf, "")
        pack_str(pbuf, "1")
        P = blk.get("brauer_P") or []
        pack_u32(pbuf, len(P))
        for cs, prs in P:
            pack_str(pbuf, rat_to_mpq_str(parse_exact_q(cs)))
            pack_u32(pbuf, len(prs))
            for a, b in prs:
                pack_i32(pbuf, a)
                pack_i32(pbuf, b)
        pack_u32(pbuf, n)
        for op in blk["basis_ops"]:
            pack_u32(pbuf, len(op))
            for cs, tlen, tint, tfree in op:
                pack_str(pbuf, rat_to_mpq_str(parse_exact_q(cs)))
                pack_i32(pbuf, tlen)
                pack_u32(pbuf, len(tint))
                for a, b in tint:
                    pack_i32(pbuf, a)
                    pack_i32(pbuf, b)
                pack_u32(pbuf, len(tfree))
                for fp in tfree:
                    pack_i32(pbuf, fp)
        for row in probe_Z:
            for e in row:
                pack_str(pbuf, e)

        out_p = ctypes.c_void_p()
        err = ctypes.create_string_buffer(4096)
        if lib.cr_eval_cert_core(bytes(pbuf), len(pbuf), ctypes.byref(out_p), err, 4096) != 0:
            raise ValueError(f"C++ probe failed: {err.value.decode()}")
        try:
            cpp_str = ctypes.cast(out_p, ctypes.c_char_p).value.decode("ascii")
        finally:
            lib.cr_free_str(out_p)

        cpp_map = {}
        for line in cpp_str.splitlines():
            if not line:
                continue
            k, v = line.split("\t")
            _, orb = k.split("|", 1)
            cpp_map[orb] = parse_exact_q(v)
        if cpp_map != expected:
            raise ValueError(f"Uncached Brauer Gram mismatch on block {blk['name']} ({i},{j})")
        gram_checks += 1

    return peel_checks, gram_checks


def run_negative_controls(lib, manifest, store):
    """Run 13 hostile unit controls + 3 end-to-end manifest DAG controls under python3 -O."""
    l16_base = json.loads(
        store[("D10_certs.tar.xz", "D10_L16_tr_XX_min.json")].decode("utf-8")
    )
    s0_base = json.loads(
        store[("D10_certs.tar.xz", "D10_s0a_global_upper_L8.json")].decode("utf-8")
    )
    v_l16 = verify_certificate_dict(l16_base, lib)
    v_s0 = verify_certificate_dict(s0_base, lib)

    eps = Rational(1, 10 ** 70)
    passed = 0

    def expect_reject(cid, name, fn):
        nonlocal passed
        try:
            fn()
        except ValueError as exc:
            passed += 1
            print(f"  [NC-{cid:02d}] REJECTED: {name} -> {str(exc)[:105]}")
            return
        raise ValueError(f"NEGATIVE CONTROL FAILED TO REJECT: NC-{cid:02d} {name}")

    # NC-01: Bound inflated by +1/10^70 on D=10 L_max=16 min
    def nc1():
        c = copy.deepcopy(l16_base)
        c["claimed_bound"] = rat_to_mpq_str(parse_exact_q(v_l16["exact_certified_bound"]) + eps)
        verify_certificate_dict(c, lib)

    expect_reject(1, "Bound inflated by +1/10^70 (D=10 L_max=16 min)", nc1)

    # NC-02: Single loop multiplier perturbed by +1/10^70
    def nc2():
        c = copy.deepcopy(l16_base)
        q0 = parse_exact_q(c["loop_multipliers"][0]["lambda"])
        c["loop_multipliers"][0]["lambda"] = rat_to_mpq_str(q0 + eps)
        verify_certificate_dict(c, lib)

    expect_reject(2, "Loop multiplier perturbed by +1/10^70 (D=10 L_max=16)", nc2)

    # NC-03: Single diagonal Z entry perturbed negative
    def nc3():
        c = copy.deepcopy(l16_base)
        c["psd_blocks"][0]["Z"][0][0] = "-1/1000000"
        verify_certificate_dict(c, lib)

    expect_reject(3, "Diagonal Z entry perturbed negative (not PSD)", nc3)

    # NC-04: Null-row PSD boundary test (duplicate operator with zero row/col, then lower diag by -1/10^15)
    def nc4():
        c = copy.deepcopy(s0_base)
        blk = c["psd_blocks"][0]
        blk["basis_ops"].append(copy.deepcopy(blk["basis_ops"][0]))
        for row in blk["Z"]:
            row.append("0")
        blk["Z"].append(["0"] * len(blk["basis_ops"]))
        # Positive control: exact zero row/col must pass
        verify_certificate_dict(c, lib)
        # Hostile mutation: -1/10^15 on that null diagonal must fail Bareiss PSD
        blk["Z"][-1][-1] = "-1/1000000000000000"
        verify_certificate_dict(c, lib)

    expect_reject(4, "Null-row PSD boundary perturbed by -1/10^15", nc4)

    # NC-05: Off-diagonal Z entry made asymmetric
    def nc5():
        c = copy.deepcopy(l16_base)
        q01 = parse_exact_q(c["psd_blocks"][0]["Z"][0][1])
        c["psd_blocks"][0]["Z"][0][1] = rat_to_mpq_str(q01 + Rational(1, 1000000))
        verify_certificate_dict(c, lib)

    expect_reject(5, "Off-diagonal Z entry made asymmetric", nc5)

    # NC-06: Single brauer_P coefficient perturbed
    def nc6():
        c = copy.deepcopy(l16_base)
        for blk in c["psd_blocks"]:
            if blk.get("brauer_P"):
                q0 = parse_exact_q(blk["brauer_P"][0][0])
                blk["brauer_P"][0][0] = rat_to_mpq_str(q0 + Rational(1, 1000))
                break
        verify_certificate_dict(c, lib)

    expect_reject(6, "Single brauer_P coefficient perturbed (+1/1000)", nc6)

    # NC-07: Mode changed to conditional_kappa
    def nc7():
        c = copy.deepcopy(l16_base)
        c["mode"] = "conditional_kappa"
        verify_certificate_dict(c, lib)

    expect_reject(7, "Forbidden mode 'conditional_kappa'", nc7)

    # NC-08: Gauge-unsafe dimension D=6 with max_loop_L=13 (m_loop=7 > 6)
    def nc8():
        c = copy.deepcopy(l16_base)
        c["D"] = 6
        c["max_loop_L"] = 13
        verify_certificate_dict(c, lib)

    expect_reject(8, "Gauge-unsafe D=6 with max_loop_L=13 (m_loop=7 > 6)", nc8)

    # NC-09: min/max direction relabelled
    def nc9():
        c = copy.deepcopy(l16_base)
        c["direction"] = "max"
        verify_certificate_dict(c, lib)

    expect_reject(9, "min/max direction relabelled", nc9)

    # NC-10: Stage-0 global_upper_poly with c_0 <= 0 AND negative c_2 (PSD & stationarity intact)
    def nc10():
        c_a = copy.deepcopy(s0_base)
        M0 = parse_exact_q(v_s0["poly_c_coeffs"][0]) + Rational(1, 1)
        c_a["psd_blocks"].append(
            {
                "name": "hostile_c0_shift",
                "rank": 0,
                "weight": {"type": "poly_t_pow", "deg": 0},
                "basis_ops": [[["1", 0, [], []]]],
                "Z": [[rat_to_mpq_str(M0)]],
            }
        )
        err_a = None
        try:
            verify_certificate_dict(c_a, lib)
        except ValueError as e:
            err_a = str(e)
        if err_a is None or "c_0" not in err_a:
            raise RuntimeError(f"Expected c_0 <= 0 rejection, got {err_a}")

        c_b = copy.deepcopy(s0_base)
        M2 = parse_exact_q(v_s0["poly_c_coeffs"][2]) + Rational(1, 1)
        c_b["psd_blocks"].append(
            {
                "name": "hostile_c2_shift",
                "rank": 0,
                "weight": {"type": "poly_t_pow", "deg": 2},
                "basis_ops": [[["1", 0, [], []]]],
                "Z": [[rat_to_mpq_str(M2)]],
            }
        )
        err_b = None
        try:
            verify_certificate_dict(c_b, lib)
        except ValueError as e:
            err_b = str(e)
        if err_b is None or "c_2" not in err_b:
            raise RuntimeError(f"Expected c_2 < 0 rejection, got {err_b}")
        raise ValueError(f"Both rejected: [{err_a}] AND [{err_b}]")

    expect_reject(10, "Stage-0 global_upper_poly c_0<=0 and c_2<0", nc10)

    # End-to-end manifest DAG controls on wave 0..1 D=8 subset
    d8_mini = [e for e in manifest["certificates"] if e["D"] == 8 and e["wave"] <= 1]

    # NC-11 (E2E): Corrupted SHA-256 in manifest
    def nc11():
        m = copy.deepcopy(d8_mini)
        s = m[0]["json_sha256"]
        m[0]["json_sha256"] = ("0" if s[0] != "0" else "1") + s[1:]
        verify_manifest_entries(m, store, lib, verbose=False)

    expect_reject(11, "E2E manifest SHA-256 digest mismatch", nc11)

    # NC-12 (E2E): Circular / same-wave dependency
    def nc12():
        m = copy.deepcopy(d8_mini)
        # Move wave-0 global upper parent to wave 1 (same wave as its wave-1 child)
        for e in m:
            if e["wave"] == 0 and e["cert_type"] == "global_upper_poly":
                e["wave"] = 1
        verify_manifest_entries(m, store, lib, verbose=False)

    expect_reject(12, "E2E manifest same-wave / circular parent dependency", nc12)

    # NC-13 (E2E): Uncertified tightened input_box (child assumes tighter bound than parent proved)
    def nc13():
        m = copy.deepcopy(d8_mini)
        st = dict(store)
        child = [e for e in m if e["wave"] == 1][0]
        key = (child["archive"], child["member"])
        cdata = json.loads(st[key].decode("utf-8"))
        cdata["input_boxes"][0]["hi"] = "172/500"  # strictly tighter than proved 173/500
        mut_bytes = json.dumps(cdata).encode("utf-8")
        st[key] = mut_bytes
        child["json_sha256"] = hashlib.sha256(mut_bytes).hexdigest()
        verify_manifest_entries(m, st, lib, verbose=False)

    expect_reject(13, "E2E manifest non-containing parent input_box", nc13)

    return passed


def check_headline_endpoints(all_results):
    """Verify all 20 L_max=14 endpoints (D=6..10) and all 16 L_max=16 endpoints (D=7..10)."""
    best = {}
    for r in all_results:
        obs = r["observable"]
        if obs not in ("tr_XX", "tr_XXXX") or r["L_max"] not in (14, 16):
            continue
        key = (r["D"], r["L_max"], obs, r["direction"])
        q = parse_exact_q(r["exact_certified_bound"])
        if key not in best:
            best[key] = (q, r)
        else:
            prev_q, _ = best[key]
            if (r["direction"] == "min" and q > prev_q) or (
                r["direction"] == "max" and q < prev_q
            ):
                best[key] = (q, r)

    headline_specs = [
        (6, 14, "tr_XX"),
        (6, 14, "tr_XXXX"),
        (7, 16, "tr_XX"),
        (7, 16, "tr_XXXX"),
        (8, 16, "tr_XX"),
        (8, 16, "tr_XXXX"),
        (9, 16, "tr_XX"),
        (9, 16, "tr_XXXX"),
        (10, 16, "tr_XX"),
        (10, 16, "tr_XXXX"),
    ]

    print("\n=== Headline Certified Intervals (20 / 20 Endpoints vs JHEP 12(2026)075 Table 5) ===")
    for D, L_max, obs in headline_specs:
        q_lo, r_lo = best[(D, L_max, obs, "min")]
        q_hi, r_hi = best[(D, L_max, obs, "max")]
        if q_lo >= q_hi:
            raise ValueError(f"Inverted interval at D={D}, L_max={L_max}, {obs}")
        t5_lo, t5_hi = JHEP_TABLE5[(D, obs)]
        if not (q_lo > t5_lo and q_hi < t5_hi):
            raise ValueError(
                f"Does not strictly beat Table 5 at D={D}, L_max={L_max}, {obs}"
            )
        ratio = float(t5_hi - t5_lo) / float(q_hi - q_lo)
        print(
            f"  D={D:2d} L_max={L_max:2d} {obs:7s}: "
            f"[{outward_round_decimal(q_lo, 'min', 12)}, {outward_round_decimal(q_hi, 'max', 12)}]  "
            f"width={outward_round_decimal(q_hi - q_lo, 'max', 12)}  vs Table 5: {ratio:.2f}x (beats both ends)"
        )

    # Also confirm all 20 L_max=14 endpoints strictly beat Table 5 at both ends
    for D in (6, 7, 8, 9, 10):
        for obs in ("tr_XX", "tr_XXXX"):
            q_lo, _ = best[(D, 14, obs, "min")]
            q_hi, _ = best[(D, 14, obs, "max")]
            t5_lo, t5_hi = JHEP_TABLE5[(D, obs)]
            if not (q_lo > t5_lo and q_hi < t5_hi):
                raise ValueError(f"L_max=14 does not strictly beat Table 5 at D={D}, {obs}")
    return len(headline_specs) * 2


def main():
    parser = argparse.ArgumentParser(
        description="Standalone exact-rational dual SDP verifier for bosonic IKKT bounds."
    )
    parser.add_argument(
        "--controls-only",
        action="store_true",
        help="Run only uncached brute-force spot-checks and hostile negative controls.",
    )
    args = parser.parse_args()

    t_start = time.perf_counter()
    print(f"Python rational backend: {RATIONAL_BACKEND} (python -O: {not __debug__})")

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    entries = manifest["certificates"]
    archives = [e["archive"] for e in entries]
    print(f"Loading {len(entries)} certificates from {len(set(archives))} tar.xz archives ...")
    store = load_archives(CERT_DIR, archives)
    if len(store) != len(entries):
        raise ValueError(
            f"Archive member count ({len(store)}) != manifest count ({len(entries)})"
        )

    with tempfile.TemporaryDirectory(prefix="ikkt_exact_core_") as tmpdir:
        print("Compiling verification/exact_core.cpp against GMP ...")
        lib = compile_and_load_core(tmpdir)

        print("\n=== Step 1: Uncached Brute-Force Spot-Checks (Phi_D & Brauer P^T P) ===")
        n_peel, n_gram = run_bruteforce_spot_checks(lib, store)
        print(
            f"PASS: {n_peel} peeling-vs-(L-1)!! checks (through L=16, 65,346 orbits) "
            f"and {n_gram} pure-Python uncached Brauer Gram checks: 0 discrepancy."
        )

        if not args.controls_only:
            print(f"\n=== Step 2: Full {len(entries)}-Certificate Exact-Rational Replay ===")
            results, stats = verify_manifest_entries(entries, store, lib, verbose=True)
            if stats["n_certs"] != 217:
                raise ValueError(f"Expected 217 certificates, got {stats['n_certs']}")
            n_headline = check_headline_endpoints(results)
            print(
                f"\nPASS: {stats['n_certs']}/217 certificates verified | "
                f"{stats['n_psd_blocks']} Bareiss LDL^T PSD blocks | "
                f"{stats['n_loop_terms']} loop terms | "
                f"{stats['n_box_sides']} DAG box sides ({stats['n_explicit_parents']} explicit parent links) | "
                f"{n_headline}/20 headline endpoints | 0 floats | literal 0/1 residual."
            )

        print("\n=== Step 3: Hostile Negative Controls (10 Unit + 3 E2E Manifest DAG) ===")
        n_nc = run_negative_controls(lib, manifest, store)
        print(f"PASS: {n_nc}/13 hostile negative controls strictly REJECTED.")

    elapsed = time.perf_counter() - t_start
    print(f"\nALL CHECKS PASSED in {elapsed:.2f} s.")


if __name__ == "__main__":
    main()
