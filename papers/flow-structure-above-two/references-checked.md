# References checked: `papers/flow-structure-above-two`

Every entry the paper cites, resolved on 2026-12-02 against its record: a DOI through the Crossref REST API
(`https://api.crossref.org/works/<doi>`), an arXiv preprint through its abstract page at the cited version
(`https://arxiv.org/abs/<id>v<n>`). Authors (family names and initials), title, venue, volume, pages or article
number and year were compared with the record and the entry corrected to it. The read scope is how much of the
source was read at the place the paper uses it.

| Key | Resolved at | Corrected | Read scope at the cited place |
|---|---|---|---|
| `BarShalomTutorial2022` | https://doi.org/10.1007/s00498-023-00351-8 | none | full text, 2026-09-09, via the ar5iv rendering of arXiv v1. Cited for the compound-matrix tools of that programme |
| `BohmPhysRev1952` | https://doi.org/10.1103/PhysRev.85.166 | none | Section 3 and Eq. (5)-(7), 2026-09-05 |
| `CollinsPRL2002` | https://doi.org/10.1103/PhysRevLett.88.040404 | note added: equation numbers are those of arXiv:quant-ph/0106024v2, the version held and read | locators checked 2026-12-02 in the held PDF (arXiv v2, full text): Eq. (15) is the joint probability table; Eqs. (13)-(14) the phased state and its Fourier form; Eq. (7) defines s by B1 = A2 + s + 1 (the no-signalling paper cited Eq. (10) for this, which is I_d as a function of r, s, t, u; corrected to Eq. (7)) |
| `DuembgenESAIM2023` | https://doi.org/10.1051/ps/2023005 | pages 461-481 added; "Moesching" corrected to "M\"osching" | Theorem 13 and Remark 4: read in the full-text HTML, 2026-09-08 (recorded in refs.bib) |
| `HeenanCostDimension2026` | companion paper: `papers/cost-across-dimension/` in this repository | none | Eq. (1) is the decomposition KL(sigma//p) = KL(sigma//p_E) - ln q, the first numbered equation of that paper (checked in its source) |
| `HeenanOrderStructure2026` | companion paper: `papers/guidance-order-structure/` in this repository | none | the study's own paper |
| `HirschSmithHandbook2005` | https://doi.org/10.1016/S1874-5725(05)80006-9 | year corrected from 2005 to 2006 (the record: issued 2006); the key keeps 2005 | Introduction (p. 4), Section 3.1 and Theorem 3.2 (p. 47), Section 3.3 (p. 55), Section 3.4 (p. 57): verbatim in the study's notes, read 2026-11-27 and 2026-12-02 from the held PDF |
| `SootlaArXiv2015` | https://doi.org/10.1109/LCSYS.2018.2841654 | none | abstract and Section 3, 2026-09-06. Cited for the equivalence between non-negative off-diagonal Jacobian entries and monotonicity with respect to an orthant |
| `ValentiniPhysLettA1991a` | https://doi.org/10.1016/0375-9601(91)90116-P | none; the sentence citing it was reworded on 2026-12-02 to cite it for its subject only (it had attributed a mechanism, chaotic mixing around nodal lines, that an abstract cannot carry) | abstract only, 2026-09-09, from a third-party collection of the author's abstracts at fourmilab.ch; the publisher's abstract page returned HTTP 405 and the full text is not held |
| `ValentiniPhysLettA1991b` | https://doi.org/10.1016/0375-9601(91)90330-B | none | abstract only, 2026-09-09, same source and same limitation as the companion paper above. Bibliographic record resolved against the Crossref REST API on 2026-09-09: volume 158, issue 1-2, pages 1-8, year 1991 |
| `WeissMargaliot2021` | https://doi.org/10.1109/LCSYS.2020.2999870 | none | full text of arXiv v1, 2026-09-09, via the arXiv HTML rendering. Cited for the control-theory programme in which k-positivity of the variational system decides k-cooperativity |

Entries in `refs.bib` the paper does not cite (BibTeX leaves them out of the bibliography): `HeenanPRBox2026`.
