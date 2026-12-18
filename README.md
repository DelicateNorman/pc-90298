# PC-90298 | Restrictions on a hypothetical nine-qubit distance-three code

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2883) · [Paper (PDF)](proof.pdf) · [Proof and sources](submission/proof.md) · [Integer weights](submission/weights.json) · [Outputs](check_output.txt) · [Log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions, 50% each for supervision and computational resources. Research, proofs, checks, code and writing with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** We give three necessary conditions on every rank-13 code projector $P$, without assuming purity.

1. Its mean overlap $\operatorname{Tr}(PQ)/13$ with any four-check Pauli sector is strictly below $25/26$. In particular the space cannot have four independent Pauli stabilizers. This is an analytic result.
2. If three independent checks act as scalars, at most seven local syndrome patterns remain. Six patterns have explicit separating inequalities, also giving robust bounds. See §§6–7 and the integer certificate.
3. For the 12-dimensional code $Q_0$ of Yu et al., $12-\operatorname{Tr}(PQ_0)>3/8$. This rules out arbitrarily close extensions and applies even after any local rotation and permutation of the physical qubits.

The question of 12 versus 13 remains open here. We neither construct a rank-13 code nor certify the whole problem infeasible.

## Reproduce the proof checks

The site specifies expert review. The proposal's candidate checker concerns explicit codes; our checks instead verify the finite parts of the necessary conditions. From the repository root using Python 3.12.3, standard library, with assertions enabled:

~~~sh
python3 -IBS submission/verify.py
python3 -IBS submission/crosscheck.py
~~~

Expect successful exits and the exact text in [check_output.txt](check_output.txt). [verify.py](submission/verify.py) enumerates local patterns, reconstructs checks and tests all physical labels in each centralizer. [crosscheck.py](submission/crosscheck.py) uses separate syndrome tables, Gaussian elimination, Walsh transforms and exact fractions. It checks that six altered certificates fail, and recomputes the known-code tally both by shifting the words and through the graph stabilizer spectrum. No LP solver, downloaded data or external service is needed.

Build the PDF with Pandoc and TeX Live (newtx and sourcesanspro installed):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Selected UTC events](trace/actions.jsonl) give technical actions, searches, drafts and outputs from the discovery process. Descriptions are edited, outputs excerpted and private paths and unrelated operations omitted. Empty output means no retained text. The final proof and verifier supersede all exploratory diagnostics.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
