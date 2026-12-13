# Six-forces note: changes from the first draft (13 December 2026)

The note now names its repository (github.com/luckyseoul/six-forces) and its Zenodo record, published under DOI 10.5281/zenodo.25142980.

## Required fixes

1. **Credit for the F5 integral.** The F5 paragraph now says the multiplier is a case of Berry and Shukla's criterion, *Hamiltonian curl forces*, Proc. R. Soc. A 471 (2015) 20150002, eq. (2.6). This is the new reference [3].
   - The paragraph states the criterion and gives (α, β, γ) = (1/2, 0, 1/3) for F5.
   - It explains that Berry tested only the indefinite kinetic energy ½(p_x² − p_y²) [1, eq. (10)], which is why he called F5 not of Hamiltonian type.
   - It adds that the criterion forces β = γ = 0 for F4, a singular matrix, and α = β = γ = 0 for F6.
   - The abstract mentions the criterion.
   - `check.py` verifies all three cases.
2. **F2 contradicts Berry's heading.** A new paragraph at the start of §3 is labelled "The count for F2 contradicts Berry's heading."
   - It quotes Berry's heading "Integrable Hamiltonian curl force" and his suggestion to look for a second polynomial invariant.
   - It says Theorem 1 rules out a second meromorphic integral, polynomial or not.
   - It gives the Lyapunov evidence: of 54 orbits started on x = 0, all bounded, 27 have exponents between 0.057 and 0.17; the other 27 are at most 0.013, mostly near 0.002. For example (y, v_x, v_y) = (0.5, 1, 0) gives 0.088. Berry's own initial data give 0.0024.
   - The abstract now says this, and the Scope box adds "contrary to its description as integrable in [1]".
3. **The 454 crossings.** The caption no longer gives a single count. It says the dots are the crossings of one integration, that the count depends on the integrator (between 451 and 464 for the settings in `plot.py`), and that every crossing lies on the section within the integration error. The figure itself now plots 453 crossings (DOP853, tolerance 1e−12):

   | Integrator | Tolerance | Crossings | Max section residual |
   |---|---|---|---|
   | DOP853 | 1e−9 | 451 | 3e−7 |
   | DOP853 | 1e−12 | 453 | 2.5e−10 |
   | LSODA | 1e−9 | 463 | 1.2e−6 |
   | LSODA | 1e−12 | 457 | 3.3e−10 |
   | Radau | 1e−9 | 455 | 4.6e−9 |
   | RK45 | 1e−10 | 464 | 1.3e−7 |

## Smaller fixes

1. **p.1.** New opening: "Positions are (x, y) and velocities (p, v)."
2. **Below (3).** The text now says that −x³∂_p raises normal degree by two and g(x)∂_v by the degree of g, so at degree three only g = x³/2 contributes.
3. **Sign conventions.** These are now stated in "First variation": {f, g} = f_y g_q − f_q g_y and X_G = G_q∂_y − G_y∂_q, so X_G f = {f, G}. §4 writes the brackets out as {y², yq} = 2y², {yq, q²} = 2q² and {q², y²} = −4yq.
4. **F1.** A sentence now notes that the polar set of J is a proper analytic subset, so a generic torus is not contained in it.
5. **Felski–Fring.** The text now adds "and do not address F5".
6. **Caption.** See required fix 3.
7. **Morales-Ruiz–Ramis–Simó.** Added under "Method and prior work" as the new reference [5]: Ann. Sci. Éc. Norm. Supér. 40 (2007) 845–884, doi 10.1016/j.ansens.2007.09.002.

Coercivity: the F5 paragraph now adds that U = ½(x² − y)² + ¾y⁴ − ½y² is bounded below and proper, so the real level sets of I5 are compact. `check.py` verifies the identity.

## Other changes

- The references are renumbered:
  - [1] Berry 2025
  - [2] Yip–Cheung
  - [3] Berry–Shukla 2015 (new)
  - [4] Ziglin
  - [5] Morales-Ruiz–Ramis–Simó (new)
  - [6] Felski–Fring
  - [7] NIST DLMF
  - [8] Ghys
- The header date is now 13 December 2026.
- Sections now follow each other without forced page breaks, so the note runs to 7 pages. The page reference to the figure is now automatic.
- The Reproducibility paragraph now lists what each script does.
- The theorem, the proofs and the closing AI-assistance line are otherwise unchanged.
