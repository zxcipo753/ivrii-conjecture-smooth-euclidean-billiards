# Finite-Order Nondegeneracy and Measure-Zero Periodic Trajectories for Smooth Euclidean Billiards

**Qian Peng and Peiwei Wu** · [Read the paper](main.pdf)

For a bounded smooth Euclidean domain of dimension $d\ge 2$, let $B$ be its specular billiard collision map. At every regular fixed point of every positive iterate $B^q$, some positive-order derivative of $B^q-\mathrm{id}$ is nonzero. This gives the regular collision-map form of the Safarov–Vassiliev conjecture and implies Ivrii’s measure-zero conjecture.

The regular periodic states lie in countable unions of smooth hypersurfaces and have Liouville measure zero. The sharp Hausdorff dimension bounds are $2d-3$ on the collision section and $2d-2$ in the unit interior phase space. Period-three trajectories in the ball attain both.

The proof shows that a formal identity on oriented lines has zero optical action, whereas a periodic polygon has positive length. The same argument applies to Plakhov’s exterior rays returning to their original oriented line. Appendix A establishes a computable uniform order bound $N(d,q)$, a $C^{N(d,q)+1}$ regularity criterion for fixed period $q$, repeated two-bounce lower bounds $N_*(d,4)\ge 7,5,3$ ($d=2,3,\ge 4$) with exact-tube versus $\epsilon^{2/7}$ near-return comparisons, and the uniform finite regularity problem across all periods.

## Files

- [main.tex](main.tex) contains the full 104-page manuscript and bibliography.
- [main.pdf](main.pdf) is the compiled paper.
- [verify/](verify/) contains 22 standalone Python checks and their runner.

## Build and verify

Run these commands from the repository root with Tectonic and Python 3 installed.

```sh
tectonic main.tex
python3 -O -I -W error -B verify/verify.py
```

The checks use the Python standard library and run offline. They test finite instances of algebraic, differential and combinatorial identities. The general theorems and the termination argument in Appendix A are proved in the paper.
