# PC-90312 | Two messages suffice in every dimension at least 140

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889) · [Paper](proof.pdf) · [Proof and references](submission/proof.md) · [Checks](check_output.txt) · [Work log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, independent checks, code and writing.

**Partial solution.** Every orthogonal triple of maximally entangled states with local dimension at least 140 admits exact one-copy discrimination. Alice sends one classical message, Bob replies, and Alice identifies the label. Alice's first effects have rank at most four. The theorem does not settle the general question in dimensions 5 through 139 or the separate two-message question in dimension four.

One extra trace constraint lets us build a POVM by convex separation. An estimate on second variations with at most seven real directions replaced controls the Gram matrix on each branch. A ball in a cone of sums of positive matrices on label pairs then allows Bob to eliminate one label. See the [proof](submission/proof.md) for the smaller cutoffs under additional linear dependencies, including 74 with at most four independent real constraints.

## Reproduction

This problem is for expert review. The proof uses no floating-point premise. With Python 3.12.3, NumPy 2.5.5 and assertions enabled, run from the repository root. The last two Python commands use the original [proposal program](https://github.com/QingyunQian/OpenProblemHunter/blob/557423a80cca2b86f4279f4dc23a2f07e9f89365/proposals/three-maximally-entangled-states-locc/verify.py). To rebuild the paper use Pandoc and TeX Live with newtx and sourcesanspro.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB submission/check.py
python3 -IB /path/to/verify.py
python3 -IB /path/to/verify.py --check-json submission/candidate.json
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Diagnostics](submission/check.py) include rational dimension checks, random pair constraints, singular and exterior controls, quartic interpolation, real traces, normal replacements and all steps of a separate eight-dimensional example. Add `--write` to regenerate [its certificate](submission/candidate.json); the default recomputes and compares it. The proposal program checks the resulting product POVM, including completeness and discrimination, not communication order or the universal theorem. [Candidate output](certificate_output.txt).

[Selected events](trace/actions.jsonl) include UTC timestamps, edited descriptions, excerpts of searches and outputs, technical drafts and an unsuccessful check. Empty output means no retained text. Private information and unrelated work are omitted. Use the paper in place of intermediate drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
