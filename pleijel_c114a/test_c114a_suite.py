"""
End-to-end verification test suite for C_{114} = Pl(Q) (Pleijel constant of the square).

Runs:
  1. Static AST audit (audit_verifiers_ast.py) under python -B -O -I -S -W error
  2. Positive control: both V1 and V2 accept cert_c114a_record.json with identical margin
  3. 20 adversarial negative controls: mutating each critical block of the certificate
     and confirming BOTH V1 and V2 independently reject every single mutation (exit != 0)
     with exact expected rejection diagnostics.
"""

import copy
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CERT_PATH = os.path.join(HERE, "certificates", "cert_c114a_record.json")
V1 = os.path.join(HERE, "verify_c114a_v1.py")
V2 = os.path.join(HERE, "verify_c114a_v2.py")
AST_AUDIT = os.path.join(HERE, "audit_verifiers_ast.py")
PY = sys.executable


def run_strict(script, args=None):
    cmd = [PY, "-B", "-O", "-I", "-S", "-W", "error", script]
    if args:
        cmd.extend(args)
    return subprocess.run(cmd, capture_output=True, text=True)


def run_both(cert_file):
    r1 = run_strict(V1, [cert_file])
    r2 = run_strict(V2, [cert_file])
    return r1, r2


def main():
    print("=== 1. Static AST Audit ===")
    ra = run_strict(AST_AUDIT)
    print(ra.stdout.strip())
    if ra.returncode != 0:
        print(ra.stderr)
        sys.exit(1)

    print("\n=== 2. Positive Control (Record Certificate) ===")
    r1, r2 = run_both(CERT_PATH)
    if r1.returncode != 0 or r2.returncode != 0:
        print("POSITIVE CONTROL FAILED!")
        print("V1:", r1.returncode, r1.stdout, r1.stderr)
        print("V2:", r2.returncode, r2.stdout, r2.stderr)
        sys.exit(1)
    print(r1.stdout.strip())
    print(r2.stdout.strip())

    with open(CERT_PATH, "r", encoding="utf-8") as fh:
        base = json.load(fh)

    def mut_bessel_lo(c):
        # Keeps 0 < j_lo < j_hi < sqrt(8), forces J_0(j_lo) <= 0!
        c["theorem"]["j_lo"] = [240482556, 10**8]
        c["theorem"]["j_hi"] = [240482558, 10**8]

    def mut_bessel_hi(c):
        # Keeps 0 < j_lo < j_hi < sqrt(8), forces J_0(j_hi) >= 0!
        c["theorem"]["j_lo"] = [240482553, 10**8]
        c["theorem"]["j_hi"] = [240482555, 10**8]

    def mut_pl_claim(c):
        c["theorem"]["pl_upper_certified"] = [68820197, 10**8]  # below (199/200)*4/j_lo^2!

    def mut_deficit_inflate(c):
        c["theorem"]["e_deficit"] = [1, 190]
        c["theorem"]["nodal_count_factor"] = [189, 190]
        c["rational_caps"]["q1_cap"] = [1, 100]  # keep q1_cap valid
        c["rational_caps"]["V_cap"] = [23, 100]  # keep V_cap valid so final contradiction fails!

    def mut_f_exceeds_h(c):
        # f(1)=1, f/r^5 >= 0, but f'(1) = -3/2 < 0 so f(r) > h(r) near r=1!
        c["parameters"]["f_poly_r"][7] = [17, 2]
        c["parameters"]["f_poly_r"][8] = [-13, 2]

    def mut_X_bar_too_small(c):
        # Subtract 1/100 on (4, 2): passes X_bar >= X_lo (margin 0.032), directly triggers Pade check!
        for row in c["level_set_polynomials"]["X_bar_ry"]:
            if row[0] == 4 and row[1] == 2:
                row[2] = row[2] * 100 - row[3] * 1
                row[3] = row[3] * 100
                break

    def mut_L_too_large(c):
        # Shift L up on (5, 3) term so L <= B*S3 fails!
        for row in c["level_set_polynomials"]["L_ry"]:
            if row[0] == 5 and row[1] == 3:
                row[2] = row[2] * 100 + row[3] * 1  # add 1/100
                row[3] = row[3] * 100
                break

    def mut_R2_too_large(c):
        # Inflate R2_lo on (2, 1) term so R^2/(rC^2) >= R2_lo fails!
        for row in c["level_set_polynomials"]["R2_lo_ry"]:
            if row[0] == 2 and row[1] == 1:
                row[2] = row[2] * 10 + row[3] * 1
                row[3] = row[3] * 10
                break

    def mut_F_too_small(c):
        # Shrink F on (2, 1) term so F * R2_lo >= 1 fails!
        for row in c["level_set_polynomials"]["F_ry"]:
            if row[0] == 2 and row[1] == 1:
                row[2] = row[2] * 10 - row[3] * 1
                row[3] = row[3] * 10
                break

    def mut_P1_cap(c):
        c["rational_caps"]["P1_cap"] = [4, 10]  # below true max ~0.491

    def mut_P2_cap(c):
        c["rational_caps"]["P2_cap"] = [5, 1000]  # below true max ~0.00865

    def mut_q1_cap(c):
        c["rational_caps"]["q1_cap"] = [9, 1000]  # q1^2 < 2*P2*e

    def mut_tau_cap(c):
        c["rational_caps"]["tau_cap"] = [2, 10]  # below true ~0.253

    def mut_Y_cap(c):
        c["rational_caps"]["Y_cap"] = [15, 100]  # below true ~0.192

    def mut_V_cap(c):
        c["rational_caps"]["V_cap"] = [22, 100]  # below V1 + Vs*e

    def mut_hausdorff_M(c):
        c["parameters"]["M_star_hausdorff"] = [999, 1000]  # below true sharp max 1!

    def mut_amgm_lam(c):
        c["amgm_scales"]["s2"] = [1, 10]  # forces lam_rho > 2*lam_B

    def mut_amgm_ev(c):
        c["amgm_scales"]["s5"] = [1, 1000]  # forces ev_coeff < 0

    def mut_final_rhs_ge_m1(c):
        # Inflate E1_cap by +2/1000: all 40 polynomial checks pass, final rhs >= m(1) fails!
        n, d = c["rational_caps"]["E1_cap"]
        c["rational_caps"]["E1_cap"] = [n * 1000 + 2 * d, d * 1000]

    def mut_Vs_cap_neg(c):
        c["rational_caps"]["Vs_cap"] = [-1, 100]  # negative Vs_cap must be rejected!

    neg_cases = [
        ("01_bessel_j_lo_above_j", mut_bessel_lo, "J_0", "J0"),
        ("02_bessel_j_hi_below_j", mut_bessel_hi, "J_0", "J0"),
        ("03_pl_claim_overstated", mut_pl_claim, "Pl(Q)", "Pl(Q)"),
        ("04_deficit_inflated_1_190", mut_deficit_inflate, "final contradiction", "final contradiction"),
        ("05_f_exceeds_h", mut_f_exceeds_h, "(h-f)", "(h-f)"),
        ("06_X_bar_pade_violation", mut_X_bar_too_small, "Q_pade", "Q_pade"),
        ("07_L_exceeds_BS3", mut_L_too_large, "B*S3", "B*S3"),
        ("08_R2_lo_overstated", mut_R2_too_large, "R^2", "R^2"),
        ("09_F_times_R2_below_1", mut_F_too_small, "F*R2", "F*R2"),
        ("10_P1_cap_too_small", mut_P1_cap, "P1_cap", "P1_cap"),
        ("11_P2_cap_too_small", mut_P2_cap, "P2_cap", "P2_cap"),
        ("12_q1_sq_below_2P2e", mut_q1_cap, "q1_cap", "q1_cap"),
        ("13_tau_cap_too_small", mut_tau_cap, "tau_cap", "tau_cap"),
        ("14_Y_cap_too_small", mut_Y_cap, "Y_cap", "Y_cap"),
        ("15_V_cap_too_small", mut_V_cap, "V_cap", "V_cap"),
        ("16_hausdorff_M_below_1", mut_hausdorff_M, "Hausdorff", "Hausdorff"),
        ("17_amgm_lam_rho_gt_2lamB", mut_amgm_lam, "lam_rho", "lam_rho"),
        ("18_amgm_ev_coeff_neg", mut_amgm_ev, "e_v", "ev_coeff"),
        ("19_final_contradiction_rhs_ge_m1", mut_final_rhs_ge_m1, "final contradiction", "final contradiction"),
        ("20_Vs_cap_negative", mut_Vs_cap_neg, "invalid cap", "invalid cap"),
    ]

    print(f"\n=== 3. Negative Controls ({len(neg_cases)} surgical dual-rejected tamper tests) ===")
    passed = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, mut, expect1, expect2 in neg_cases:
            c = copy.deepcopy(base)
            mut(c)
            p = os.path.join(tmpdir, name + ".json")
            with open(p, "w", encoding="utf-8", newline="\n") as fh:
                json.dump(c, fh)
            r1, r2 = run_both(p)
            msg1 = r1.stderr.strip().splitlines()[-1] if r1.stderr.strip() else ""
            msg2 = r2.stderr.strip().splitlines()[-1] if r2.stderr.strip() else ""
            if r1.returncode == 0 or r2.returncode == 0:
                print(f"FAIL negative control {name}: V1 rc={r1.returncode}, V2 rc={r2.returncode}")
                sys.exit(1)
            if expect1 not in msg1 or expect2 not in msg2:
                print(f"FAIL diagnostic mismatch {name}: V1=({msg1}) expect={expect1} | V2=({msg2}) expect={expect2}")
                sys.exit(1)
            print(f"  [PASS] {name}: V1=REJECT ({msg1}) | V2=REJECT ({msg2})")
            passed += 1

    print(f"\nALL TESTS PASSED: 1 AST audit + 1 positive control + {passed}/{len(neg_cases)} dual-rejected negative controls.")


if __name__ == "__main__":
    main()
