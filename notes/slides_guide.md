This file adds project rules and examples to the global guide `~/.claude/guides/slides_guide.md`; read that first. Rules below are from the user's reviews and edits (2026-12-01, 2026-12-02) of `notes/slides.tex`.

## Storyline and wording

- Storyline: problem → network model, DC-OPF → load distribution → price regions in load space → probability integrals over regions → error-model parameters and their uncertainty → probability flow under parameter perturbation → results per quantity per parameter sensitivity.
- Order: network → price regions → probability integrals → error-model parameters → their 1-D / skew / correlation illustrations → reference changes (data) → results.
- The price-region intro sets up the world: one panel, no forecast mark, no density. The distribution comes on the next slide (probability integrals). How the forecast point was chosen stays out of the deck.
- Never write "QMC"; spell out quasi-Monte Carlo (the acronym clashes with another one in use).
- Volume vs facet illustrations: volume = density change inside a region; facet = density height at the boundaries (times speed), not a height change.

## Titles

- The title supports the storyline (error model → parameter uncertainty → price uncertainty → methods). NY and Texas are scenarios, never compared in a title (global "Titles").

## Figures

- Panel titles abbreviate the dataset as NY / TX (or NYISO / ERCOT).
- Axis and colorbar labels: $\xi_B$, $\xi_D$ (MW) for load errors, $\lambda_B$ ($/MWh) for price.
