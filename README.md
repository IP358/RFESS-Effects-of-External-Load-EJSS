# Joint Kinetic Responses to External Load in the Rear-Foot-Elevated Split Squat: Influence of Velocity and Step Length

R code for the statistical analysis in the above manuscript (under revision at the *European Journal of Sport Science*).

## Overview

The study examined how external load (40, 60 and 80% 1-RM) affects joint kinetic and vertical ground reaction force (vGRF) waveforms in the rear-foot-elevated split squat in 21 young adults, and whether the response to load is associated with squat velocity or step length.

## Analysis

**Waveform models.** Multilevel function-on-scalar regression, fitted as pointwise linear mixed-effects models (Cui et al., 2022) with a random intercept and random load slope for each participant:

1. Load + inter-limb asymmetry
2. Model 1 + velocity and velocity × load
3. Model 1 + step length and step length × load

Model 1 is also fitted to vertical pelvis acceleration and vertical system power.

**Phase model.** Random-intercept mixed-effects model of mean eccentric and concentric values, including a load × phase interaction.

**Inference.** Participant-level non-parametric bootstrap: 95% simultaneous confidence bands for waveforms (2500 iterations; Myllymäki et al., 2017) and 95% percentile intervals for discrete outcomes (1000 iterations). Variance explained follows Rights & Sterba (2019).

## Files

| File | Description |
|---|---|
| `[script_name].R` | [What it does] |

## Requirements

- R [version]
- `lme4` [version]
- `mgcv` [version]
- `ggplot2` [version]
- [Other packages, including the one used for R²]

## Input data

Participant data are not included in this repository. [State whether they are available on request.]

The script expects [file format] with one row per [participant × session × repetition × time point] and these columns:

| Column | Description |
|---|---|
| `[participant]` | Participant ID |
| `[session]` | Session |
| `[repetition]` | Repetition number |
| `[time]` | Normalised time (concentric onset at 50%) |
| `[load_cwc]` | External load (% 1-RM), centred as described in the manuscript |
| `[asym]` | Signed inter-limb asymmetry in peak front-leg vGRF (body weight) |
| `[vel_cb]` | Participant-level velocity |
| `[step_cb]` | Participant-level step length |
| `[outcome]` | Joint moment, vGRF or other waveform value |

## Usage

1. Place the input data in `[folder]`.
2. Set the file path at the top of the script.
3. Run `[script_name].R`.

## Contact

[Name, email]
