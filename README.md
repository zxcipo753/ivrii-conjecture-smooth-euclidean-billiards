# Finite-Order Nondegeneracy and Measure-Zero Periodic Trajectories for Smooth Euclidean Billiards

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669) · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [TeX source](main.tex) · [Lean 4 archive](IvriiEuclideanLean_4K.tar.gz) · [Python checks](verify/) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25222791)

For a bounded smooth Euclidean domain of dimension $d\ge 2$, let $B$ be its specular billiard collision map. At every regular fixed point of every positive iterate $B^q$, some positive-order derivative of $B^q-\mathrm{id}$ is nonzero. This gives the regular collision-map form of the Safarov–Vassiliev conjecture and implies Ivrii’s measure-zero conjecture.

A periodic polygon has positive length, whereas a full transverse formal identity on oriented lines has zero optical action. This local obstruction also applies to exterior rays returning to their original oriented lines. The unit ball attains both dimension bounds already at period three. Appendix A determines optimal orders for short returns and compares tubes about exact returns with sets of approximate returns.

## Manuscript and finite checks

The [paper](main.pdf) gives the proofs and the bibliography. Page 104 of the 105-page PDF describes the verification. To rebuild the paper and run all 22 standalone checks from the repository root, use Tectonic and Python 3.8 or later.

```sh
export OMP_NUM_THREADS=1
tectonic -X compile main.tex
python3 -O -I -W error -B verify/verify.py
```

The scripts use only the Python standard library. They test finite algebraic, differential and combinatorial identities, including the square orbit and degree-seven planar examples. The field arguments and the termination proof in Appendix A are separate from these tests.

## Lean 4 verification

The dimension is $d\ge 2$ throughout. Here $N(d,q)$ denotes the least bound $N_*(d,q)$ of Theorem A.1.

In Lean 4, `Ivrii.Formal.Uniform.all_spec` proves zero optical action for full transverse formal identities on oriented lines with a final isometry (Theorem B), the dynamical theorem (Theorem A) and the uniform finite-order theorem without additional hypotheses, establishing the cubic norm and quartic sign tests, algebraic transfer, both quadric power-norm assertions, nonalgebraic transfer and freeness at nonalgebraic ends of reduced paths. For bounded smooth Euclidean domains in every dimension $d \ge 2$, each positive collision iterate $q$ has finite-order nondegeneracy at every regular fixed point, with a computable least positive uniform bound $N(d,q)$ that also gives detection and fixed-set nullity on the section for $C^{N(d,q)+1}$ boundaries. Lean proves nullity, countable smooth hypersurface covers and sharp Hausdorff dimension bounds $2d-3$ and $2d-2$ for the regular periodic set on the cosine-weighted collision section and its unit-speed suspension in interior phase space with induced surface measure, respectively, and proves phase-space nullity of grazing and finite-time collision accumulation in both time directions. Identification with a separately defined continuous-time flow, comparison with other Liouville normalizations and the spectral deduction of the two-term Weyl law are outside these results. A scan of 1,608 project source files found no `sorry`, custom axioms or `native_decide`, and the logs record two Lean replays of 1,422 modules each and a successful Rust `nanoda_bin` check of 107,591 declarations exported from 13 roots whose only axioms are `propext`, `Classical.choice` and `Quot.sound`.

### Locating the statements

The paths below are relative to the extracted archive. The definitions are in `IvriiEuclideanLean/SpecGate.lean` and the conjunction is proved in `IvriiEuclideanLean/Uniform/Master.lean`. The audit in `Audit.lean` checks six types and requests the axioms of thirteen named declarations.

| Paper | Lean proposition | Projection of `all_spec` |
| --- | --- | --- |
| Theorem B, $d=n+1$ with $n\ge 1$ | `Ivrii.TheoremB` | `.1` |
| Theorem A | `Ivrii.TheoremA` | `.2.1` |
| Theorem A.1 | `Ivrii.UniformFiniteOrder` | `.2.2` |

The coincident-flag step uses `coincidentFlagCoverData_exists` in `IvriiEuclideanLean/Uniform/Pillar6CoincidentFlagB.lean` for **linked consecutive steps**. Its ten explicit inputs are `SC`, `hfinA`, `hlink`, `hrank_mid`, `hfree_orig`, `hfree_M`, `hG_closed`, `hF₀_closed`, `hcoll_eq` and `hcoinc`. The path reduction supplies the cut equality, full rank, two freeness facts, two differential-closure facts and the field equality. These conditions are discharged before `all_spec`.

### Checking the saved evidence

Use Bash 5 on x86-64 Linux with GNU coreutils, tar, gzip, Python 3 and the usual Unix text utilities. Start in the repository root. The archive unpacks directly into the destination directory.

```bash
set -euo pipefail
export OMP_NUM_THREADS=1
archive=IvriiEuclideanLean_4K.tar.gz
digest=4d90872f071621aea3cd8263b0ccf5f9a79ffca8963943f436b4cf2dc30c8652
printf '%s  %s\n' "$digest" "$archive" | sha256sum -c -
work=$(mktemp -d)
mkdir "$work/project"
tar -xzf "$archive" -C "$work/project"
cd "$work/project"
bash verify.sh --evidence-only
```

This checks the manifests, sources and saved results without running Lean or Rust. The file `RUN` points to the log directory. The four recorded checks have different scopes.

| Recorded check | Coverage |
| --- | --- |
| `lake --wfail build` and the Lean audit | 5,080 build jobs, six type checks and thirteen axiom reports |
| `leanchecker` | 1,422 project modules replayed from imports |
| `leanchecker-paranoid` | The same 1,422 modules with the hardened checker |
| `leanexport` piped to `nanoda_bin` | 107,591 declarations, including transitive dependencies of the thirteen roots listed in `roots` |

The two replay logs are byte-identical. Their contents establish the module lists. The recorded tool digests and completion times distinguish the two invocations. The other 186 project files appear in `.c291/evidence/unbuilt` and were source-scanned only.

### Repeating the computation

Continue in the same Bash session. The [official Linux x86-64 distribution of Lean 4.35.0](https://github.com/leanprover/lean4/releases/tag/v4.35.0) supplies **all six executables**, including both replay tools, the exporter and the Rust checker. Use Git, curl and unzip. The commands check the ZIP and then each executable against the saved hashes. Keep `lake-manifest.json` intact. It pins [Mathlib](https://github.com/leanprover-community/mathlib4/commit/56a005855ea17e0b0958f73ec801ae140b0a1679) at `56a005855ea17e0b0958f73ec801ae140b0a1679`.

```bash
zipfile="$work/lean-4.35.0-linux.zip"
curl -fL --retry 3 -o "$zipfile" \
  https://github.com/leanprover/lean4/releases/download/v4.35.0/lean-4.35.0-linux.zip
printf '%s  %s\n' \
  c8531faaa4a93d5a4dae0c742cbc1bd42a2993594d02f93a9d629ebf299fb2c8 \
  "$zipfile" | sha256sum -c -
unzip -q "$zipfile" -d "$work"
export PATH="$work/lean-4.35.0-linux/bin:$PATH"
unset LEAN_PATH LEAN_SYSROOT
run=$(cat RUN)
prefix=$(lean --print-prefix)
awk -v bin="$prefix/bin/" '{sub(/^.*\//, "", $2); print $1 "  " bin $2}' \
  "$run/tools.sha256" | sha256sum -c -
lean --version | cmp "$run/lean-version" -
lake exe cache get
bash verify.sh
```

The fresh run builds the project, completes the saved module inventory, audits the declarations, runs both replays and sends the export directly to Rust. It writes new logs to a separate `recheck.*` directory. A successful run ends with `Full replay passed.`

### Source identification

The formal statements were compared with the [paper at commit `040c79bbccfa5cb41e6ee86d44c75912117ea722`](https://github.com/zxcipo753/ivrii-conjecture-smooth-euclidean-billiards/tree/040c79bbccfa5cb41e6ee86d44c75912117ea722). The following SHA-256 values identify that comparison copy.

| File at the pinned commit | SHA-256 |
| --- | --- |
| `main.tex` | `ae0a980bfc9d21ae57e7b159ee6644b819f2920fa8e48e07f4d1ca61c1086061` |
| `main.pdf` | `c37d571cf5c026c33e9ca2e464b7b50c8dfe37cf98d06c5b8a39b76abc30687f` |
