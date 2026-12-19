# Counting oscillatory modes of the scalar feedback problem

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Physics Commons PC-90341](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90341) · [14-page proof](proof.pdf) · [Text and references](submission/proof.md) · [Cross-checks](audit.md) · [Test output](check_output.txt) · [Log](log.md) · [Timed technical excerpts](trace/actions.jsonl)

**Claim: full solution.** The two terms in [#3136](https://github.com/OpenRSI-Foundation/physics-commons/issues/3136) hold on every specified sequence. Formula (1) also gives a negative square-root term and two logarithmic terms with bounded remainder. The proof first excludes the unbounded frequency tail, then compares the true determinant to the Gaussian kernel with relative accuracy on a growing disk, and only then counts roots. The equations, scope and previous compact-window calculation are in [the proposal note](https://github.com/DelicateNorman/scalar-feedback-spectrum/tree/de4736223b6e89b3a5903f1886b4627e7e163058).

## Reproduction

There is no official checking program. With assertions enabled and Python 3.12.3, SymPy 1.14.0 and mpmath 1.3.0, run from this directory:

```sh
python3 -I -B submission/endpoint.py
python3 -I -B submission/identities.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
```

The first script evaluates the **comparison model only** to check the endpoint expansion. It does not shoot the physical profile. The second checks exact local and asymptotic identities. The last line rebuilds the paper with Pandoc and TeX Live with New TX and Source Sans Pro.

OpenAI Codex (gpt-6.3-astra xhigh), Python, SymPy, mpmath, Ruff, Pandoc, TeX Live, Poppler, GitHub CLI, curl, arXiv and DLMF. Selected redacted technical events, not a full transcript; final texts and scripts supersede draft excerpts. Original text and data CC BY 4.0, code Apache-2.0. Quoted sources retain their terms.
