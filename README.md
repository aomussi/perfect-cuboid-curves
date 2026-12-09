# Computations for "Curves of Genus at Most One on the Perfect Cuboid Surface"

These scripts reproduce the computations of Appendix A. They need only Python 3 and its standard library.

```sh
sh run_all.sh
```

This runs every step from scratch and writes one log per step to `out/run/`. The console output lists the exit code and running time of each step.

| Step | Script | Paper |
|---|---|---|
| A1_g4 | `g4.py` | Proposition 3.1, Appendix A.1 |
| A2_checks | `prop32/checks.py` | Lemma 3.3, Appendix A.2 |
| A3_cusp | `prop32/cusp.py` | Lemma 3.5, Appendix A.3 |
| A4_mirrors_GammaP, A4_mirrors_Lambda | `prop32/mirrors.py` | Lemma 3.6, Appendix A.4 |
| A4_detcheck | `prop32/detcheck2.py` | Lemma 3.6, Appendix A.4 |
| A5_geod, A5_detcheck | `geod_fixed.py`, `prop32/detcheck2.py` | table in Appendix A.5 |
| A5_sweep | `sweep_fixed.py` | sweep in Appendix A.5 |
| A5_crossing | `crossing_test.py` | Lemma 5.1(2), Appendix A.5 |

The computations in A.5 are consistency checks. The proofs do not use them.

`g4.py` writes the pickle `out/run/g4.pkl` with the groups $G_4$, $K_4$ and $F$ modulo $4$. The later steps read it. `prop32/checks.py` also writes `prop32/gp.pkl`, in which $K_4$ plays the role of $F$, so that the same scripts compute with $\Gamma_P$ instead of $\Lambda$.
