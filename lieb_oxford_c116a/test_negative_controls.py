#!/usr/bin/env python3
"""Hostile 24-case negative-control test suite for both zero-float verifiers (V1 and V2)."""

import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parent
CERT_PATH = ROOT / "c116a_certificate.json"
V1_PATH = ROOT / "verify_c116a_v1.py"
V2_PATH = ROOT / "verify_c116a_v2.py"


def build_mutations(base):
    muts = []

    def add(name, fn):
        muts.append((name, fn))

    # 1-2: Raw JSON float and NaN injection
    add("01_json_float_literal", lambda d: None)  # handled specially as raw text
    add("02_json_nan_constant", lambda d: None)   # handled specially as raw text

    # 3-5: Schema and core parameter tampering
    def m_schema(d): d["schema"] = "wrong_schema"
    add("03_bad_schema", m_schema)

    def m_z0(d): d["z0"] = 6
    add("04_bad_z0", m_z0)

    def m_rs(d): d["rs"] = "1224744871/1000000000"  # rs^2 < 3/2
    add("05_rs_below_sqrt3_2", m_rs)

    # 6-8: Rogers kappa and final UB / delta tampering
    def m_kappa(d): d["kappa"] = "7796355/10000000"  # strictly below exact Rogers kappa
    add("06_kappa_below_rogers", m_kappa)

    def m_ub(d): d["upper_bound"] = "1450787519640/1000000000000"  # 1 ULP tighter than true UB
    add("07_ub_too_tight", m_ub)

    def m_delta_ub(d): d["delta"] = "3249/1000000000"  # smaller delta cannot prove 3250 UB
    add("08_delta_mismatch_ub", m_delta_ub)

    # 9-12: Lemma 1 variance table tampering
    def m_var_e(d): d["variance"]["table"][0][0][0] = 600000  # e = 0.6 > 1/2 (scale=1000000)
    add("09_variance_e_gt_half", m_var_e)

    def m_var_pt(d): d["variance"]["table"][0][5] = [200000, 0]  # fails pointwise Bernstein
    add("10_variance_pointwise_fail", m_var_pt)

    def m_var_tau(d): d["tau"] = "1515/2500"  # 0.6060 fails N=64 integrated positivity
    add("11_variance_tau_too_large", m_var_tau)

    def m_var_shape(d): d["variance"]["table"].pop()
    add("12_variance_missing_row", m_var_shape)

    # 13-16: Lemma 3 pair-budget tampering
    def m_share_sum(d): d["share"][0][7] += 1
    add("13_budget_share_sum_10001", m_share_sum)

    def m_share_neg(d):
        d["share"][0][0] = -1
        d["share"][0][7] += 1
    add("14_budget_negative_share", m_share_neg)

    def m_share_short(d):
        # Move 8000 from rho=3.0 into rho=1.08 (< 6/5) -> violates short budget B_*(27/50)
        d["share"] = [[0] * 8 for _ in d["share"]]
        d["share"][0][7] = 8500
        d["share"][-1][0] = 1500
    add("15_budget_short_range_exceeded", m_share_short)

    def m_rho_low(d): d["rho"][0] = "107/100"
    add("16_rho_below_108", m_rho_low)

    # 17-21: Global beta-interval coverage & row admissibility tampering
    def m_row0_bp(d): d["rows"][0]["bp"] = "1/2"
    add("17_row0_bp_nonzero", m_row0_bp)

    def m_row_gap(d): d["rows"][5]["bp"] = "999/1000"
    add("18_row_coverage_gap", m_row_gap)

    def m_last_rp(d): d["rows"][-1]["rp"] = "1/100"
    add("19_last_row_rp_nonzero", m_last_rp)

    def m_mout_gt_min(d): d["rows"][1]["m_out"] = "999/1000"
    add("20_row_m_out_gt_m_in", m_mout_gt_min)

    def m_rmax_le_bp(d): d["rows"][1]["rmax"] = d["rows"][1]["bp"]
    add("21_row_rmax_le_bp", m_rmax_le_bp)

    # 22-24: Direct local row inequality Phi < delta and spike tampering (on fast row 0 / row 1!)
    def m_row0_phi(d): d["rows"][0]["m_in"] = "8/10"
    add("22_row0_phi_below_delta", m_row0_phi)

    def m_spike_uncovered(d): d["rows"][1]["spikes"].pop(0)
    add("23_spike_uncovered_bin", m_spike_uncovered)

    def m_spike_zero_q(d):
        bx = d["rows"][1]["spikes"][0]
        bx["m"] = "c"
        bx["c"] = 0
        bx.pop("qt", None)
        bx.pop("qa", None)
        bx.pop("q", None)
    add("24_spike_witness_zero_q", m_spike_zero_q)

    return muts


def run_verifier(vpath, cpath):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", str(vpath), str(cpath)]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    return res.returncode, (res.stderr.strip() or res.stdout.strip()).splitlines()[-1] if (res.stderr or res.stdout) else ""


def main():
    t0 = time.time()
    base = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    muts = build_mutations(base)
    passed = 0
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        for name, fn in muts:
            cpath = tmp_dir / (name + ".json")
            if name == "01_json_float_literal":
                raw = CERT_PATH.read_text(encoding="utf-8").replace('"z0":5', '"z0":5.0', 1)
                cpath.write_text(raw, encoding="utf-8", newline="\n")
            elif name == "02_json_nan_constant":
                raw = CERT_PATH.read_text(encoding="utf-8").replace('"z0":5', '"z0":NaN', 1)
                cpath.write_text(raw, encoding="utf-8", newline="\n")
            else:
                mut = copy.deepcopy(base)
                fn(mut)
                cpath.write_text(json.dumps(mut, separators=(",", ":")), encoding="utf-8", newline="\n")
            rc1, msg1 = run_verifier(V1_PATH, cpath)
            rc2, msg2 = run_verifier(V2_PATH, cpath)
            if rc1 == 0 or rc2 == 0:
                sys.stderr.write(f"NEGCTRL FAIL on {name}: V1 rc={rc1} ({msg1}) | V2 rc={rc2} ({msg2})\n")
                sys.exit(1)
            passed += 1
            print(f"[PASS {passed:02d}/{len(muts)}] {name:30s} V1(rc={rc1}) V2(rc={rc2})", flush=True)
    print(f"ALL {passed}/{len(muts)} HOSTILE NEGATIVE CONTROLS REJECTED BY BOTH V1 AND V2 ({time.time()-t0:.1f}s)!")


if __name__ == "__main__":
    main()
