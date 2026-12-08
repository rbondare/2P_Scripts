# Why does a brief pause not lower the axons on 11-06 and 11-11? (RB24)

Code: `axon analysis/state_by_field/pauses_look.py` (`pauses_look.py figure` redraws). Built 2026-12-08. Figure `pauses.png`, numbers `results.txt`, `pauses.csv`.

| change at a brief pause | other days | 11-06 and 11-11 |
|---|---|---|
| pause length | 12.3 s | 3.2 s |
| ball speed (1 = fast running) | -0.38 | -0.41 |
| face motion (ln) | -0.73 | -0.41 |
| pupil area | -13 % | -3 % |
| axon signal | -6.0 % | +0.3 % |

- The pauses were real (the ball slowed as much), but the face slowed less and the pupil barely shrank: the mouse seems to have stayed aroused through them.
- Short pauses only (2-5 s) give the same picture, so pause length does not explain it.
- Axons against pupil **while running only**: above chance on 8 of 9 other days, 0 of 3 recordings on 11-06, 2 of 2 on 11-11 (weaker).
- Pupil tracking on 11-06 is good (< 1 % bad frames), but the pupil was large and varied little (SD within running 8-11 % of its size, 14-31 % on most other days).

## Reading
On these dates the mouse was in a steadier, more continuously active state, and the flat axons fit that.
It does **not** rule out a weaker signal on 11-06: the axons there follow neither pupil nor face at any time, and a different focal plane is still possible
(stage 1 of `same_field_days` found higher vessel contrast on 11-06).
