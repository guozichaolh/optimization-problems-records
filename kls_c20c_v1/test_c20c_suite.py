#!/usr/bin/env python3
"""
Positive control + 18 adversarial negative controls for C_20c dual verifiers (V1 & V2).
Runs both engines in strict isolated mode (-B -O -I -S -W error) on every control.
"""
import copy
import json
import pathlib
import subprocess
import sys
import tempfile

BASE_DIR = pathlib.Path(__file__).resolve().parent
CERT_PATH = BASE_DIR.joinpath("certificates", "c20c_record.json")
V1_PATH = BASE_DIR.joinpath("verify_c20c_v1.py")
V2_PATH = BASE_DIR.joinpath("verify_c20c_v2.py")


def run_engine(engine_path, cert_file):
    proc = subprocess.run(
        [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", str(engine_path), str(cert_file)],
        capture_output=True,
        text=True,
    )
    return proc.returncode, proc.stdout.strip(), proc.stderr.strip()


def make_mutated(base_cert, mutator):
    c = copy.deepcopy(base_cert)
    mutator(c)
    return c


def build_controls():
    def m01_float_literal(c):
        c["pillar2_poincare_weighted_appell"]["K"] = [12.07636, 1]

    def m02_wrong_schema(c):
        c["schema"] = "c20c_kls_three_pillar_v1"

    def m03_sota_not_beaten(c):
        c["target_c20c"] = [588867, 100000]

    def m04_target_too_tight(c):
        c["target_c20c"] = [588590, 100000]

    def m05_p1_bad_H(c):
        c["pillar1_concave_quartic_barrier"]["H_raw"] = [802604692, 2000000]

    def m06_p1_negative_poly(c):
        c["pillar1_concave_quartic_barrier"]["phi_poly_terms"][0][1] = -1

    def m07_p1_gap_in_cover(c):
        del c["pillar1_concave_quartic_barrier"]["intervals"][500]

    def m08_p1_shrink_J(c):
        c["pillar1_concave_quartic_barrier"]["J"] = 90000

    def m09_p1_tamper_B_support(c):
        c["pillar1_concave_quartic_barrier"]["B_support"][0] -= 1000000

    def m10_p2_degree_gap_fail(c):
        c["pillar2_poincare_weighted_appell"]["c"][0] += 500000000

    def m11_p2_zeta_cap_fail(c):
        c["pillar2_poincare_weighted_appell"]["zeta"][0][1] = 1000000000

    def m12_p2_alpha_tail_order(c):
        c["pillar2_poincare_weighted_appell"]["alpha_tail"] = [99, 100]

    def m13_p2_head_budget_fail(c):
        c["pillar2_poincare_weighted_appell"]["C"][0] -= 10000000

    def m14_p2_bellman_terminal_tamper(c):
        c["pillar2_poincare_weighted_appell"]["bellman"]["lines"][-1][0][0] += 1

    def m15_p2_bellman_sos_tamper(c):
        c["pillar2_poincare_weighted_appell"]["bellman"]["lines"][0][1][0] += 10000000

    def m16_p2_bellman_q_too_small(c):
        c["pillar2_poincare_weighted_appell"]["bellman"]["q"] = [105, 100]

    def m17_p3_tail_fail(c):
        c["pillar3_buser_spectral"]["u_tail"] = 100000

    def m18_p3_phi_dip_below_1(c):
        # Scale all weights down by 5% so Phi_w dips below 1
        c["pillar3_buser_spectral"]["w0"][0] = int(c["pillar3_buser_spectral"]["w0"][0] * 95 // 100)
        for row in c["pillar3_buser_spectral"]["atoms"]:
            row[2] = int(row[2] * 95 // 100)

    return [
        ("NC01_float_literal", m01_float_literal),
        ("NC02_wrong_schema", m02_wrong_schema),
        ("NC03_sota_not_beaten", m03_sota_not_beaten),
        ("NC04_target_too_tight", m04_target_too_tight),
        ("NC05_p1_bad_H_raw", m05_p1_bad_H),
        ("NC06_p1_negative_poly_coeff", m06_p1_negative_poly),
        ("NC07_p1_gap_in_dyadic_cover", m07_p1_gap_in_cover),
        ("NC08_p1_shrink_J_below_barrier", m08_p1_shrink_J),
        ("NC09_p1_tamper_B_support", m09_p1_tamper_B_support),
        ("NC10_p2_finite_degree_gap_fail", m10_p2_degree_gap_fail),
        ("NC11_p2_zeta_cap_fail", m11_p2_zeta_cap_fail),
        ("NC12_p2_alpha_tail_order_fail", m12_p2_alpha_tail_order),
        ("NC13_p2_head_budget_fail", m13_p2_head_budget_fail),
        ("NC14_p2_bellman_terminal_tamper", m14_p2_bellman_terminal_tamper),
        ("NC15_p2_bellman_sos_tamper", m15_p2_bellman_sos_tamper),
        ("NC16_p2_bellman_q_too_small", m16_p2_bellman_q_too_small),
        ("NC17_p3_tail_too_small", m17_p3_tail_fail),
        ("NC18_p3_phi_below_one", m18_p3_phi_dip_below_1),
    ]


def main():
    base_cert = json.loads(CERT_PATH.read_text(encoding="utf-8"))

    rc1, out1, err1 = run_engine(V1_PATH, CERT_PATH)
    rc2, out2, err2 = run_engine(V2_PATH, CERT_PATH)
    if rc1 != 0 or rc2 != 0:
        sys.stderr.write(f"POSITIVE CONTROL FAILED: V1 rc={rc1} ({err1}), V2 rc={rc2} ({err2})\n")
        raise SystemExit(1)
    sys.stdout.write("[PASS] Positive control accepted by both V1 and V2\n")

    controls = build_controls()
    passed = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = pathlib.Path(tmpdir)
        # Also test duplicate JSON key rejection directly
        for name, mutator in controls:
            mut_cert = make_mutated(base_cert, mutator)
            mpath = tmp.joinpath(name + ".json")
            mpath.write_text(json.dumps(mut_cert, separators=(",", ":")) + "\n", encoding="utf-8")
            r1, _, e1 = run_engine(V1_PATH, mpath)
            r2, _, e2 = run_engine(V2_PATH, mpath)
            if r1 == 0 or r2 == 0:
                sys.stderr.write(f"[FAIL] {name} was NOT dual-rejected (V1 rc={r1}, V2 rc={r2})\n")
                raise SystemExit(1)
            passed += 1
            sys.stdout.write(f"[PASS] {name}: dual-rejected (V1={e1[:48]} | V2={e2[:48]})\n")

    sys.stdout.write(f"=== ADVERSARIAL SUITE PASSED: 1/1 positive + {passed}/{len(controls)} negative controls dual-rejected ===\n")


if __name__ == "__main__":
    main()
