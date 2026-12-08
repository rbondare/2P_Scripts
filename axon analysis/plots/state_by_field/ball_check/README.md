# Is running read correctly from the video? (RB24, against the ball)

Code: `axon analysis/state_by_field/ball_check.py` (`ball_check.py figure` redraws). Built 2026-12-08. Figure `ball_check.png`, numbers `results.txt`, `agreement.csv`.

**Video running** = motion in the forepaw strip of the body video above 2.89 gray levels. **Ball running** = above 30 mm/s from the raw ball readings.
The older pipeline's "ball not usable" flag was not applied: it rejects any recording that seems to run more than 70 % of the time.

## Agreement
- 13 of 15 long ball logs (>= 10 min) agree in 81-98 % of frames. Fail: 11-12 14:08 (11 %, camera frames lost) and 11-23 14:10 (72 %); both are left out of the axon tests.
- The video sees 90-100 % of ball running but often only 55-90 % of ball rest: paws can move without turning the wheel.
- Short logs (about 1 min): 10-27 15:34 93 %, 10-29 17:52 57 % (cut-off log, timing off by seconds; that recording is still used).
- Timing: video starts match ball starts to about 0.2 s; video stops come about 0.6 s late.

## Axon result with the ball deciding instead (same recordings and stretches)
| | video | ball |
|---|---|---|
| Step at running start (7 recordings) | +7.3 % | +6.5 % |
| Step at stop (8) | -6.0 % | -4.2 % |
| Change at a brief pause (11) | -2.6 % | -1.6 % |
| Up-and-down, running / not (6) | 0.66x | 0.61x |

Same direction everywhere. The drop at a brief pause is the least robust.
