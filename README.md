# An exact certificate for ten-point powerset partition games

## Problem Statement

Partition all nonempty subsets of a nonempty finite set into $m$ nonempty blocks. After choosing a first point freely, each later point comes from a member disjoint from the chosen points whose block already has a member meeting them. Wiesner asks whether there is a terminal play that activates at least $\lceil m/2\rceil$ blocks. [MathOverflow 455120](https://mathoverflow.net/questions/455120)

## Main Result

The conjecture holds for every ground set of size at most ten. This certificate proves the five outstanding block counts, $m=25,\ldots,29$, at both nine and ten points. The conjecture at larger ground-set sizes remains open here. [Earlier few-block bound](https://github.com/Thaumy810975/powerset-partition-terminal-covers) · [Earlier density bound](https://github.com/Thaumy810975/powerset-partition-game-density)

## How to Verify

Run `python3 verify.py` with Python 3.10 or later. It checks 3,007 terminal-cover profiles and prints `PASS: exhaustive certificate with 15 exact refinements`. Run `python3 verify.py --direct` to check each profile by counting contained subsets directly. Both modes compare the computations to [certificate.json](certificate.json). The [English PDF](proof.pdf), [LaTeX source](proof.tex), and [Chinese proof](中文证明.md) explain why these checks cover every partition in the two remaining ranges. Run `tectonic proof.tex` to rebuild the PDF.

## Proof Overview

A play that never reaches the target can have only short legal prefixes, which bounds the number of witnesses for moves. A smallest cover by terminal plays assigns each point a set of terminal labels. Blocks are homogeneous for these labels. Within each profile, count how many witness pairs can be removed by splitting the subsets of each signature into blocks. Even the largest permitted saving leaves more witnesses than a short game can have.

## AI Assistance Disclosure

Zhang Weizhi (Capital Medical University) directed the project. OpenAI Codex developed the proof, wrote and ran the verifier, and drafted the materials. The arithmetic certificate can be reproduced with the Python standard library. Independent human review has not been recorded.

The code is under the [MIT license](LICENSE). The prose, PDF, and certificate are under [CC BY 4.0](LICENSE-CC-BY-4.0.txt).
