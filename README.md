# Certified Combinatorial & Optimization Bounds (`optimization-problems-records`)

Public archive of independently verified, zero-float / pure-integer certified bounds and configurations for open problems tracked in [`teorth/optimizationproblems`](https://github.com/teorth/optimizationproblems) and public combinatorial catalogues.

Published here as a reproducible, timestamped public record prior to upstream submissions / pull requests.

---

## Summary of Certified Results

| Directory | Problem | Claimed Certified Result | Reference / Prior SOTA (checked 2026-12-31) | Verification Discipline |
| :--- | :--- | :--- | :--- | :--- |
| [`sidorenko_c117/`](sidorenko_c117/) | Reverse Sidorenko constant for 2D posets ($C_{117}$) | $\kappa \ge 1.145886856897885$ (multi-tier verified from $1.143819$ up to $1.145886$) | `1.123` published / `1.1426*` unrefereed (`[Vig2026]`) | Pure-integer round-down C# DP (`12/12` self-tests) + independent Python pure-integer verifier (`5/5` unit tests) + adversarial review |
| [`ntil_c98/`](ntil_c98/) | No-Three-In-Line ($C_{98}$) | Three new `rot4` grid records: `n=276: 480`, `n=314: 548`, `n=380: 660` | `n=276: 479`, `n=314: 544`, `n=380: 656` (`thomasprellberg.github.io/ntil/`) | Standalone AST-audited zero-float Python verifier (`4/4` unit tests) + exact JSON & RLE round-trip verification |
| [`triang_c111/`](triang_c111/) | Max planar triangulations asymptotic base ($C_{111}$) | $C_{111} > 9.083096588634722$ (Twin-$K_{64}$, closes 93.8% of gap to $K_\infty$) | `9.083095` ([RW2023] JACM) / `9.083096580428` (`[Sch2026-111a]`) | Static zero-float C# 3-prime 60-bit NTT certifier + AST-audited pure-Python stdlib verifier (`20/20` unit tests) + adversarial review |
| [`turan_c42a/`](turan_c42a/) | Turán's pure power sum constant ($C_{42a}$) | $R_n \ge 1261/2500 = 0.5044^*$ for all $n \ge 1$ | `5043/10000 = 0.5043*` (`[Tir2026-42a-v4]`) | Dual algorithmically orthogonal AST-audited zero-float Python 3 stdlib verifiers (`2^40` binary V1 + `10^15` decimal V2, `0` shared non-`main` defs, `12/12` dual-rejected negative controls, 27-slab `36,513,648`-leaf certificate) |
| [`qmc_c50a/`](qmc_c50a/) | Quantum Max Cut approximation ratio ($C_{50a}$) | $C_{50a} \ge 625827/1000000 = 0.625827^*$ (13-component continuous `hyb_ps_unif` + `exp_unif`) | `78227/125000 = 0.625816*` (`[Col2026-50a]`) | Dual algorithmically orthogonal AST-audited zero-float Python 3 stdlib verifiers (`2^96` binary V1 + `10^28` decimal no-`fractions` V2, `0` shared non-`main` defs, `13/13` dual-rejected negative controls, `15,140` gap-free leaves) |

---

## Quick Independent Verification

Each problem directory is self-contained with its own certificates, solver/certifier source, standalone verifier, unit tests, verification log, and technical audit opinion:

```bash
# 1. C_98 (No-Three-In-Line): zero external dependencies (< 1s)
cd ntil_c98
python -m unittest discover -s tests -v
python verify_ntil.py ntil_276_480_rot4.json
python verify_ntil.py ntil_314_548_rot4.json
python verify_ntil.py ntil_380_660_rot4.json

# 2. C_111 (Max Triangulations): zero-float Python stdlib suite (~7s) + .NET 10 certifier
cd ../triang_c111
python -m unittest discover -s tests -v
python verify_c111.py certificates/c111_k10_exact.json

# 3. C_117 (Reverse Sidorenko): .NET 10 build + self-tests + Python verifier
cd ../sidorenko_c117
dotnet build solver/SidorenkoSolver.csproj -c Release
./solver/bin/Release/net10.0/SidorenkoSolver --selftest
python tests/test_verify_sidorenko.py
python verify_sidorenko.py --boost33 0 --nsteps 3 certificates/boxsquircle_p260_w18_n280_t5_3.json
```

---

## AI Assistance Disclosure

All mathematical derivations, solver implementations, certificate formats, independent zero-float verifiers, and adversarial audits in this repository were developed with substantial assistance from AI research and coding agents. Every reported bound and configuration has been mechanically verified by deterministic pure-integer / zero-float verification scripts and unit test suites included in this repository. Independent human review and third-party replay are welcome.

## License

MIT License (see [`LICENSE`](LICENSE)).
