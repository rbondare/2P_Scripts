# Why do some recordings differ? Three checks on every recording (RB24, RB22)

Code: `axon analysis/state_by_field/threechecks.py` (`threechecks.py figure` redraws), then `loom_probe.py`. Built 2026-12-08.
Figure `three_checks.png`, numbers `results.txt`, `checks.csv`.

## The checks (rules in the script)
1. Could a link have been seen? Two random halves of the fibres agree, and the recording is long enough.
2. Did the mouse's state vary? Time not running, pupil, face.
3. Did the mean axon signal follow the state (one trace from running, face and pupil)?

The rules were written after the 11-06 results were known, so this is not a blind test of 11-06. They are applied the same way to every recording.

## Verdicts
- RB24: 11 follow, 11-11 14:52 weakly, 11-11 16:26 does not, 5 cannot tell (all four 11-06 recordings and one short one).
- RB22: 4 follow, 1 weakly, 10-28 15:03 does not (it runs strongly the *wrong* way, r = -0.47; the recording with many down-going fibres).

## 11-06
- The fibres share almost no fluctuation there (halves agree 0.0-0.3; 0.54-0.97 on every other recording).
- The same axons were imaged, about as bright as on 11-05, and the mouse's face, pupil and running barely changed.
- **Added afterwards:** on 15:55 and 16:04 the looming disc still drove the axons (+2.6 %, random moments -0.1 % [-1.0, +0.8], p < 0.001; other days +3.1 %).
  So the imaging picked up activity; what was missing were the axons' own ups and downs. This points to state. The main 13:17 recording has no such stimulus.

## What goes with a weak link (RB24, 13 recordings)
How much the behaviour varied (face r = 0.86, running -0.84, pupil 0.75). Not brightness, noise or brain movement, nor rewards or licks.
Caution: less variation lowers a correlation by itself, and most facts drift with date.

## Water and reward
Logs give hit rate and trials, so rewards earned: 86 on 11-06 13:17, against 75 + 32 on 11-05. Lick rate was lower (46 per minute against 105 and 59),
as on 11-09, 11-11 and 10-28. The `weight` field in the logs is a constant 20 (a default). Water restriction and body weight are not in these files.

RB22 10-28 15:39 shows 476 licks per minute, which is not possible over a whole recording: its lick log is unreliable.

## What would settle it
Change the state on purpose inside a session (air puffs or sounds, a stretch with the wheel locked), especially when the mouse runs without stopping.
