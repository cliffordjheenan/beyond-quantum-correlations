# References checked: `papers/cost-across-dimension`

Every entry the paper cites, resolved on 2026-12-02 against its record: a DOI through the Crossref REST API
(`https://api.crossref.org/works/<doi>`), an arXiv preprint through its abstract page at the cited version
(`https://arxiv.org/abs/<id>v<n>`). Authors (family names and initials), title, venue, volume, pages or article
number and year were compared with the record and the entry corrected to it. The read scope is how much of the
source was read at the place the paper uses it.

| Key | Resolved at | Corrected | Read scope at the cited place |
|---|---|---|---|
| `AcinPRA2002` | https://doi.org/10.1103/PhysRevA.65.052325 | none | sections read 2026-09-07 from the ar5iv rendering of arXiv:quant-ph/0111143 -- abstract, introduction, the two-qutrit result and the alternative-measures discussion. Cited for three things, each verified: (i) the maximal violation 1 + sqrt(11/3) = 2 |
| `BohmPhysRep1987` | https://doi.org/10.1016/0370-1573(87)90024-X | none | sections read 2026-09-07 from the PDF -- part I, section 2. Cited for the distinction between an effect fixed by the form of a guidance field and one fixed by its magnitude |
| `BohmPhysRev1952` | https://doi.org/10.1103/PhysRev.85.166 | none | bibliographic record, resolved against Crossref 2026-09-06. Cited for provenance of the guidance equation |
| `CirelsonLettMathPhys1980` | https://doi.org/10.1007/BF00417500 | none | bibliographic record, resolved 2026-09-05; DOI confirmed. Cited for the bound, whose value is written out in the text |
| `ClauserPhysRevLett1969` | https://doi.org/10.1103/PhysRevLett.23.880 | none | bibliographic record, resolved against Crossref 2026-09-06. Cited for the correlation combination, which is written out in the text |
| `CollinsPRL2002` | https://doi.org/10.1103/PhysRevLett.88.040404 | note added: equation numbers are those of arXiv:quant-ph/0106024v2, the version held and read | locators checked 2026-12-02 in the held PDF (arXiv v2, full text): Eq. (15) is the joint probability table; Eqs. (13)-(14) the phased state and its Fourier form; Eq. (7) defines s by B1 = A2 + s + 1 (the no-signalling paper cited Eq. (10) for this, which is I_d as a function of r, s, t, u; corrected to Eq. (7)) |
| `FonsecaPRA2015` | https://doi.org/10.1103/PhysRevA.92.030101 | none | sections read 2026-09-07 from the ar5iv rendering of arXiv:1504.01601, whose preprint title differs from the published one -- "There is no anomaly in the nonlocality of two entangled qutrits" |
| `FonsecaPRA2018` | https://doi.org/10.1103/PhysRevA.98.042105 | first author corrected from "Fonseca, E. A." to "Fonseca, A." (the record: Alejandro Fonseca) | sections read 2026-09-07 from the ar5iv rendering of arXiv:1805.09451 -- abstract, introduction, and every passage containing "anomal" |
| `HallBranciardPRA2020` | https://doi.org/10.1103/PhysRevA.102.052228 | none | full text, 2026-09-16: Eq. (2) restricts to separable models, Eq |
| `HeenanOrderStructure2026` | companion paper: `papers/guidance-order-structure/` in this repository | none | the study's own paper |
| `HeenanPRBox2026` | companion paper: `papers/pr-box-cost/` in this repository | none | not applicable; companion papers by the same author, self-archived pending a repository deposit. |
| `MethotQIC2007` | https://doi.org/10.26421/QIC7.1-2-10 | none | abstract, arXiv:quant-ph/0601210v1, read 2026-12-02: non-maximally entangled states are more non-local "for all the measures of non-locality proposed to date: Bell inequalities, the Kullback-Leibler distance, ...". Carries the sentence |
| `MousaviArXiv2025` | https://doi.org/10.1088/1402-4896/ae098c | note added: equation numbers are those of arXiv:2509.13856v1, the version read | Eqs. (21)-(22): verbatim in the study's notes, sections read 2026-11-27 (arXiv v1) |
| `PironioPhysRevA2003` | https://doi.org/10.1103/PhysRevA.68.062102 | none | Proposition 4: verbatim in the study's notes, full text read 2026-09-06 |
| `PitowskyPRA2008` | https://doi.org/10.1103/PhysRevA.77.062109 | none | abstract only, the arXiv abstract page (v3): "a tight constraint on the rate of local boxes that must be present in every quantum correlation is derived". Cited for that |
| `TonerPhysRevLett2003` | https://doi.org/10.1103/PhysRevLett.91.187904 | none | abstract and search-result summary only, 2026-09-06. Not read in full |
| `ValentiniPhysLettA1991a` | https://doi.org/10.1016/0375-9601(91)90116-P | none | abstract only, 2026-09-09, from a third-party collection of the author's abstracts at fourmilab.ch; the publisher's abstract page returned HTTP 405 and the full text is not held |
| `ValentiniPhysLettA1991b` | https://doi.org/10.1016/0375-9601(91)90330-B | none | abstract only, 2026-09-09, same source and same limitation as the companion paper above. Bibliographic record resolved against the Crossref REST API on 2026-09-09: volume 158, issue 1-2, pages 1-8, year 1991 |
| `ValentiniWestman2005` | https://doi.org/10.1098/rspa.2004.1394 | journal written in full | abstract only (OpenAlex record): "a coarse-grained H-function (equal to minus the relative entropy of rho with respect to /psi/^2)". Cited for the functional and its sign convention |
| `VanDamIEEETIT2005` | https://doi.org/10.1109/TIT.2005.851738 | none | full text, 2026-09-06, from the arXiv PDF, 36 pages, text extracted and searched. The primary source for a Kullback-Leibler measure of nonlocality |
