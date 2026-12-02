# Literature pass: "Total positivity decides whether a two-particle guidance flow is monotone"

Done 2026-12-02, at draft time. Searches, with every query and what they do not cover:
`sources/searches/2026-12-02-literature-pass-five-papers.md`, continuing `2026-11-27-are-the-four-papers-still-new.md`
and `search-total-positivity-monotone-flows.md` (private to the study). Keys are in `refs.bib`.

## 1. Provenance: what the paper takes from outside

| Key | Taken | Place | Read |
|---|---|---|---|
| DuembgenESAIM2023 | total positivity and likelihood-ratio order; that order and the usual stochastic order | Theorem 13, Remark 4 | those sections |
| HirschSmithHandbook2005 | monotone flows; limits on long-term behaviour, autonomous case | introduction p. 4; Section 3.4, p. 57 (preprint pages) | those sections |
| SootlaArXiv2015 | Metzler Jacobian and monotonicity | Definition 2 and the statement after it, arXiv v3 | sections, v3; cited as published |
| WeissMargaliot2021 | k-cooperativity decided on the Jacobian | whole | full text, arXiv v1 |
| BarShalomTutorial2022 | compound matrices | whole | full text, arXiv v1; cited as published (Math. Control Signals Syst. 35, 467) |
| CollinsPRL2002 | joint probabilities | Eq. (15) | full text |
| ValentiniPhysLettA1991a, b | relaxation to equilibrium | abstracts | abstract only |
| BohmPhysRev1952 | guidance equation | notes held | sections |

## 2. Where this result and published ones part

The control-theory programme puts its positivity condition on the system's Jacobian or its compounds. Here it sits on the
matrix of squared branch amplitudes, which is outside the dynamics. No published result conflicts with the paper's.

## 3. Attribution, and what changed

- That total positivity of order two gives non-negative covariance of increasing functions is standard. The paper had
  cited Karlin and Rinott 1980 for it at second hand, which supports nothing about what that paper says. The article could
  not be opened, so the citation is gone and the step is now derived: the covariance is a positive combination of the
  2x2 minors, Eq. (2), checked numerically on 2,000 random laws with d = 2 to 5 to `1e-13`.
- The sentence on asymptotic behaviour had cited Smith's 1995 monograph, unread. It now cites Hirsch and Smith, read, and
  says that the flow here is non-autonomous, so the theorems do not apply to it as stated.

## 4. Is it new

"To our knowledge the criterion is not in the literature" (Scope) rests on the searches above. They do not cover
vocabulary not guessed, and the paper says so.
