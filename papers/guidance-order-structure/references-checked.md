# References checked: `papers/guidance-order-structure`

Every entry the paper cites, resolved on 2026-12-02 against its record: a DOI through the Crossref REST API
(`https://api.crossref.org/works/<doi>`), an arXiv preprint through its abstract page at the cited version
(`https://arxiv.org/abs/<id>v<n>`). Authors (family names and initials), title, venue, volume, pages or article
number and year were compared with the record and the entry corrected to it. The read scope is how much of the
source was read at the place the paper uses it.

| Key | Resolved at | Corrected | Read scope at the cited place |
|---|---|---|---|
| `BohmPhysRev1952` | https://doi.org/10.1103/PhysRev.85.166 | none | bibliographic record, resolved against Crossref 2026-09-06. Cited for provenance of the guidance equation, which is written out |
| `CirelsonLettMathPhys1980` | https://doi.org/10.1007/BF00417500 | none | bibliographic record, resolved 2026-09-05; DOI confirmed against Crossref 2026-09-06. Cited for the bound 2 sqrt 2 |
| `ClauserPhysRevLett1969` | https://doi.org/10.1103/PhysRevLett.23.880 | none | bibliographic record, resolved against Crossref 2026-09-06. Cited for the correlation combination, which is written out in the text |
| `CollinsPRL2002` | https://doi.org/10.1103/PhysRevLett.88.040404 | note added: equation numbers are those of arXiv:quant-ph/0106024v2, the version held and read | locators checked 2026-12-02 in the held PDF (arXiv v2, full text): Eq. (15) is the joint probability table; Eqs. (13)-(14) the phased state and its Fourier form; Eq. (7) defines s by B1 = A2 + s + 1 (the no-signalling paper cited Eq. (10) for this, which is I_d as a function of r, s, t, u; corrected to Eq. (7)) |
| `ContopoulosRegChaosDyn2020` | https://doi.org/10.1134/S1560354720050056 | none | abstract, arXiv:2009.05867, read 2026-12-02: a generic mechanism for chaos; order and chaos coexist; weak entanglement dominated by ordered trajectories. Carries the sentence |
| `DartoisArXiv2026` | https://arxiv.org/abs/2603.23065v3 | none | abstract and targeted full-text query, 2026-09-06. v3 is current and carries this title; no journal reference registered |
| `DewdneyJPhysA1987` | https://doi.org/10.1088/0305-4470/20/14/016 | none | abstract only (OpenAlex record), which states a causal interpretation of a double Stern-Gerlach experiment with particle trajectories for an initial singlet state. Cited for that |
| `EfthymiopoulosJPhysA2007` | https://doi.org/10.1088/1751-8113/40/43/008 | none | abstract, arXiv:0709.2038v1, read 2026-12-02 (https://arxiv.org/abs/0709.2038v1): "We demonstrate the existence of a saddle point (called X-point) in the vicinity of the nodal point which plays a key role in the manifestation of exponential sensitivity of the orbits ... We finally demonstrate the mechanism by which this complex generates chaos." Carries the sentence. (Earlier: bibliographic record and a secondary summary only.) |
| `HirschSmithHandbook2005` | https://doi.org/10.1016/S1874-5725(05)80006-9 | year corrected from 2005 to 2006 (the record: issued 2006); the key keeps 2005 | Introduction (p. 4), Section 3.1 and Theorem 3.2 (p. 47), Section 3.3 (p. 55), Section 3.4 (p. 57): verbatim in the study's notes, read 2026-11-27 and 2026-12-02 from the held PDF |
| `SootlaArXiv2015` | https://doi.org/10.1109/LCSYS.2018.2841654 | none | sections read 2026-09-07 from the ar5iv rendering -- the abstract, which names the Kamke-Muller condition, and the definitions section, which gives Definition 2 ("a matrix is Metzler if its off-diagonal elements are nonnegative") and the statement that non-negative off-diagonal partial derivatives hold if and only if the system is monotone with respect to the non-negative orthant, extendable to other orthants and cones. Cited for that statement, which had previously rested on a monograph recorded as read only at the level of its bibliographic record |
| `TowlerProcRSocA2012` | https://doi.org/10.1098/rspa.2011.0598 | journal written in full | abstract only, 2026-09-05. DOI and arXiv version resolved |
| `TzemosArXiv2025` | https://doi.org/10.3390/e27080832 | none | abstract, 2026-09-06. THE PAPER THIS ONE ANSWERS |
| `ValentiniPhysLettA1991a` | https://doi.org/10.1016/0375-9601(91)90116-P | none | abstract only, 2026-09-09, from a third-party collection of the author's abstracts at fourmilab.ch; the publisher's abstract page returned HTTP 405 and the full text is not held |
| `ValentiniPhysLettA1991b` | https://doi.org/10.1016/0375-9601(91)90330-B | none | abstract only, 2026-09-09, same source and same limitation as the companion paper above. Bibliographic record resolved against the Crossref REST API on 2026-09-09: volume 158, issue 1-2, pages 1-8, year 1991 |

Entries in `refs.bib` the paper does not cite (BibTeX leaves them out of the bibliography): `ValentiniPhysLettA2002`.
