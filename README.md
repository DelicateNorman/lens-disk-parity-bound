# Maximal source disks and both lens parities

Partial solution for [PC-91004](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983), by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions of 50% each.

Read [proof.pdf](proof.pdf) or [proof.md](proof.md) for the upper bound $C_*<0.29924$. Section 5 is the finite certificate, and Section 7 gives a version with variable counts. The sharp constant is still open.

## Reproduce the certificate

From this directory run the following with the Python standard library. We used Python 3.12.3.

```sh
python3 verify.py
```

The script proves the rational estimates in Section 5 and rejects four increased costs and a separate 512-panel bound. In the script R, B and K denote the constants $\rho,b,k$. The function outside bounds the exterior infimum on the positive side. The two final cost outputs labeled inside and outside refer to the inside and outside of the unit disk in the derivative plane. The output should match the first six lines of [check_output.txt](check_output.txt).

## Additional checks

The independent numerical diagnostics use SciPy 1.18.1. Run without Python optimization.

```sh
python3 audit.py
```

Compare the remaining lines of [check_output.txt](check_output.txt) allowing for numerical rounding. This second script uses continuous minimization and computes the negative integral on an infinite interval. It samples the divergence by centered real and imaginary differences on 1,600 local quadratic deflections. These checks do not establish the inequalities on the continuum.

Read [log.md](log.md) and [actions.jsonl](actions.jsonl) for the research record and selected timestamped excerpts. Earlier experiments in the excerpts are superseded by Section 5 and verify.py.

Rebuild the PDF with `sh rebuild.sh` using Pandoc, TeX Live with newtx, latexmk and Poppler. This creates build/ and replaces proof.pdf.
