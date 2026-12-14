# Figure 6. What explains the axon signal: the stimulus or the behaviour?

**Alone, whisking explains most (R² 0.34 in spontaneous time, 0.48 in visual-stimulus epochs); the stimulus alone 0.11 there**
**Adding pupil to the stimulus-only model adds most: +0.37 in visual-stimulus epochs (stimulus alone 0.11)**; **Taking pupil out of the full model costs most (R² 0.06 lost in visual-stimulus epochs); taking the stimulus out costs -0.00**; **In visual-stimulus epochs the stimulus alone gets R² 0.11, behaviour alone 0.58, everything 0.57**

**a**, One recording. Grey: the population signal (mean of fibres, % of brightness), shaded: stimulus trials. Coloured: what a model fitted on the rest of the recording predicts
for these minutes (held out: 60 s stretches of the recording were left out together with 10 s on either side); top, a model that knows only when the stimuli came; middle, one that
knows only the behaviour (pupil, whisking, face motion, running, saccades, licks); bottom, both. R² = share of the variance of the whole recording explained in the minutes held out.
**b-e**, One column per epoch: spontaneous (no stimulus, as in Figure 1), and the 0-8 s after a flash, an expanding or receding loom, a moving bar, a square. All from one model per
recording, fitted on all of its time and scored separately in each epoch. R² is measured against the resting level of the recording (the spontaneous mean), so a response above rest
counts as something to explain. **b**, each source alone. **c**, what a source adds to a model that knows only the stimulus (R² with it minus R² of the stimulus alone).
**d**, what is lost when a source is taken out of the full model (its unique part; negative = the model predicts new time worse with it than without it).
**e**, the stimulus alone, all behaviours together without the stimulus, and everything.
Bars: RB24 mean over its recordings with the 95 % interval (recordings resampled); dots: every recording, colour = mouse; grey dashes: chance, the 95th percentile of the RB24 mean when the
signal is shifted by at least 2 min against the model (100 shifts, same folds and penalty search). A source that is not in a recording (RB23: no whisking, no running; licks: only lick-task
recordings) is left out of that recording; the "everything" model therefore differs between recordings.

- RB24, Spontaneous (14 rec.): stimulus only -0.01, behaviour only 0.47, everything 0.47.
- RB24, Flash (4 rec.): stimulus only 0.01, behaviour only 0.45, everything 0.46.
- RB24, Expanding loom (4 rec.): stimulus only 0.11, behaviour only 0.62, everything 0.64.
- RB24, Receding loom (1 rec.): stimulus only 0.27, behaviour only 0.56, everything 0.53.
- RB24, Moving bar (2 rec.): stimulus only 0.04, behaviour only 0.68, everything 0.66.
- RB24, Square (10 rec.): stimulus only 0.01, behaviour only 0.44, everything 0.44.
- RB22, Spontaneous (1 rec.): stimulus only 0.04, behaviour only 0.24, everything 0.24.
- RB22, Flash (1 rec.): stimulus only -0.02, behaviour only 0.43, everything 0.45.
- RB22, Expanding loom (1 rec.): stimulus only -0.02, behaviour only 0.19, everything 0.09.
- RB22, Receding loom (1 rec.): stimulus only 0.04, behaviour only 0.33, everything 0.36.
- RB23, Spontaneous (1 rec.): stimulus only 0.17, behaviour only 0.60, everything 0.59.
- RB23, Flash (1 rec.): stimulus only -0.04, behaviour only 0.57, everything 0.59.
- RB23, Expanding loom (1 rec.): stimulus only -0.17, behaviour only 0.32, everything 0.26.
- RB23, Moving bar (1 rec.): stimulus only 0.08, behaviour only 0.58, everything 0.56.

Method (encoding.py): ridge regression, penalty chosen inside the training part; stimulus = one onset kernel per stimulus type (bins of 0.5 s to 4 s, then 1 s to 10 s); pupil = size and
rate of change; whisking, face motion and running as boxcar means at lags -1 to +4 s; saccades and the pump as event kernels; every analog trace filtered like the axon signal
(drift +-150 s removed, 0.5 s smoothing). Folds are 60 s stretches dealt round-robin over five folds, so every fold contains trials of every stimulus.
Stimulus and behaviour are not independent (a loom also dilates the pupil and makes the mouse whisk): a source that explains much alone but loses little when taken out shares
its explanation with others, and what it shares cannot be assigned. The stimulus kernels are learned from 10-50 trials per recording; where they predict held-out trials worse than
nothing, the difference in d is negative. Depth movement of the brain and neuropil contamination are not measured by any column of the model; panel b of the supplement shows the same model
on the surroundings and on control spots.

**R² is a variance, so it is blind to a small mean response.** The change at the stimulus in the same units and windows as Figure 4 (RB24 mean, population signal, % of brightness; mean of
the recordings' trial means; `Figure6_left_over.csv`): flash +3.0 % raw, +3.9 % left after the behaviour-only model, +1.2 % after the full model (4 rec.); loom expand +3.9 % raw, +2.5 % left after the behaviour-only model, +0.7 % after the full model (4 rec.); loom recede +1.5 % raw, +2.1 % left after the behaviour-only model, -0.0 % after the full model (1 rec.); bar -0.9 % raw, +0.5 % left after the behaviour-only model, +0.3 % after the full model (2 rec.). A stimulus response of 2-4 % that is left after the behaviour is therefore still there when the "stimulus lost when removed"
bars sit at 0: it is small against the fluctuations of about 8 % inside the window. A response of that size put into the real signal is found in some recordings and not in others
(`fig6_model.py power`).

## Figure 6, supplement
**a**, Every fibre of every recording, behaviour-only R² against stimulus-only R² in each epoch (dots above the dashed diagonal: the behaviour explains the fibre better; colour = mouse).
**b**, The same two models on the surroundings of the fibres and on hand-picked control spots in the same recordings (not axons): if the stimulus-only model explains them as well as the
axons, the stimulus effect is not axonal (light leaking into the detector, shared neuropil). Bars RB24 mean, dots recordings.
