# Do flashes and looming discs move the axons more when the mouse is still? (RB22, RB23, RB24)

Code: `axon analysis/state_by_field/stim_state.py` (`stim_state.py figure` redraws). Built 2026-12-08. Figure `stimuli.png`, numbers `results.txt`, `trials.csv`.

**Response** = change of F - Fneu from the 2 s before to 0.3-2.5 s after onset (full surroundings subtracted: the screen leaks light into the detector).
**Held trials** = the mouse kept doing what it was doing for 3 s before and after. Compared inside each recording; p from shuffled labels.

## Result (held trials, recordings marked pool = yes)
| | still | running | difference, p |
|---|---|---|---|
| Flash | +1.2 % (14 trials) | +1.2 % (64) | 0.0, p 0.98 |
| Looming disc | +0.4 % (7) | +2.0 % (24) | -1.6, p 0.29 |
| Task square (comparison) | -0.5 % (128) | 0.0 % (358) | -0.5, p 0.32 |

**No difference found.** With so few still trials, a difference as large as the response itself could be missed.

## A trap worth knowing
Counting **all** trials gives "much stronger when still" (flash +6.6 % against 0.0 %). That is the mouse starting to run during the response window,
which raises the signal by itself. Flashes do not make it start: 35 % of still trials, against 39 % at random still moments of the same recordings.

Intervals are too narrow where a recording has only 1-2 still trials; go by the p value.
