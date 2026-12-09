# Do all axons follow running equally? (RB24, RB22)

Code: `axon analysis/state_by_field/fibres.py` then `fibre_checks.py` (`... figure` redraws). Built 2026-12-08.
Figures `fibres.png`, `fibre_checks.png`; numbers `results.txt`, `checks.txt`, `fibres.csv`.

**Response** = (step at running starts - step at stops) / 2. **Strength** = share of the common signal a fibre carries, measured away from every start and stop.

## Result (17 recordings, 276 fibres)
- Fibres differ, repeatably: odd against even switches r = 0.95; spread beyond chance in 17 of 17 recordings.
- Matched fibres in other recordings of the same field: r = 0.59 (8 of 10 pairs positive).
- Part is strength (r = 0.61 with response); what strength does not predict also repeats (r = 0.80 between halves, 0.47 between recordings).
- 68 % of fibres go up in both halves, 25 % go down in both.

## Are the fibres that go down real?
Three conditions were set before looking; **one fails.**
| condition | result |
|---|---|
| still down without neuropil subtraction | passes (97 %) |
| differ from the others while immobile | passes (pupil correlation +0.02 against +0.37, 10 of 10 recordings) |
| static control spots swing much less | **fails** (spread 0.73 of the fibres') |

So they **cannot be told apart from an effect of movement**. While immobile they do not go down with the pupil either; they simply do not follow it.
Repeating between recordings is not proof of biology, because the geometry that makes a movement artefact repeats too.

## What can be said
Axons differ in how strongly they carry the state signal: fibres that rise more with running also follow the pupil more while immobile
(across fibres r = 0.60, 10 of 10 recordings). No evidence that is safe for axons **suppressed** by running.
A second, calcium-independent colour channel or a z-stack of the field would settle it.
