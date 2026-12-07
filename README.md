# How many days ahead can the weather be forecast?

**Butterfly effect and predictability limit: the Lyapunov exponent of the Lorenz system, translated into days of forecast.**
Dynamical systems · chaos · ODEs (Runge–Kutta 4) · Python, NumPy, Manim

![Divergence of two almost identical simulations](figures/divergence.png)

📄 [PDF report (7 pages)](lorenz_report.pdf) · 🎬 [Explainer video (5 min)](video/lorenz_video.mp4) · 🇫🇷 [French version of this project](https://github.com/Ashraf-Parasha/lorenz-weather-predictability)

## Research question

If we knew the state of the atmosphere almost perfectly, **how long would a forecast remain reliable?** And would measuring
the atmosphere better make it possible to forecast a month ahead?

## One-line answer

In the Lorenz system, two simulations starting **one millionth** apart diverge: the error doubles every **0.77 time units**
(Lyapunov exponent **λ = 0.901**, reference 0.9056, a 0.5% deviation). Transposed to the atmosphere, this gives a horizon of
about **two weeks**, and measuring 10 times more accurately gains only **about 5 days**.

## Data

A numerical simulation project with no external dataset. The atmospheric orders of magnitude (error-doubling time, analysis
error) come from the literature cited below.

## Method

1. **Model.** Lorenz system (1963), σ = 10, ρ = 28, β = 8/3, integrated with Runge–Kutta 4 (step 0.005).
2. **Twin simulations.** 200 starting points taken on the attractor; for each, a second simulation identical except for x₀ + 10⁻⁶.
3. **Lyapunov exponent.** The separation grows as δ(t) ≈ δ₀ e^{λt}: the slope of ln δ(t), averaged over the 200 pairs, is fitted.
4. **Validation.** Benettin's method (renormalisation along a long trajectory) and Sprott's value (2003).
5. **Horizon.** The simulations are "no longer alike" when the separation reaches 10% of the typical distance between two
   random states. Theoretical horizon: T = ln(Δ/δ₀) / λ.

## Results

| Quantity | Value |
|---|---|
| λ from the slope (200 pairs) | **0.901** |
| λ from Benettin's method | 0.902 |
| Reference λ (Sprott 2003) | 0.9056 |
| Doubling time ln 2 / λ | 0.77 units |
| Measured horizon (median, 80% of pairs between) | **15.0** (13.0 to 17.3) units |
| Theoretical horizon ln(Δ/δ₀)/λ | 16.0 units |

**From the model to real weather.** The reasoning is in terms of the number of error doublings. In the atmosphere,
large-scale errors double in 1.5 to 2 days, and the error of current analyses is 1/100 to 1/1000 of the typical spread,
i.e. 7 to 10 doublings:

| Doubling time | Initial error 1/100 | Initial error 1/1000 |
|---|---|---|
| 1.5 days | 10 days | 15 days |
| 2 days | 13 days | 20 days |

Hence a horizon of **10 to 20 days**, consistent with Lorenz (1969) and Zhang et al. (2019). The horizon depends only on the
**logarithm** of the initial error: this is why the weather will never be forecast a month ahead, whatever the satellites.

![Twin trajectories on the attractor](figures/trajectories.png)

## Limitations

- Lorenz 63 has 3 variables, the atmosphere millions; the conversion into days relies on two external assumptions.
- In the real atmosphere, small scales (thunderstorms) saturate faster, which shortens the horizon even further.
- The 10% threshold is a choice; multiplying it by 10 shifts the horizon by only 2.5 units.
- Error growth varies across the attractor (13 to 17 units), just as some weather situations are more predictable than others.

## Reproduce

```bash
pip install -r requirements.txt
python lorenz.py                                         # results (about 15 s), figures, results.json
cd video && python prepare.py && cd ..
cd report && python export_data.py && pdflatex report.tex
```

Video (optional, Manim; the explainer video needs LaTeX for its formulas):

```bash
cd video && python prepare.py && python music.py 335.2
manim -r 1920,1080 --fps 30 -o lorenz_video scene_report.py VideoRapport                  # English
VIDEO_LANG=fr manim -r 1920,1080 --fps 30 -o lorenz_video_fr scene_report.py VideoRapport  # French
```

The background music is synthesised by `video/music.py`, with no external samples.

## Repository structure

| File | Role |
|---|---|
| `lorenz.py` | RK4 integration, twin simulations, Lyapunov (slope and Benettin), horizon, figures |
| `video/` | Bilingual explainer video, its scene and its music |
| `lorenz_report.pdf`, `report/` | 7-page report and its LaTeX source (TikZ/pgfplots figures) |

## References

- E. N. Lorenz (1963), *Deterministic Nonperiodic Flow*, J. Atmos. Sci.
- E. N. Lorenz (1969), *The predictability of a flow which possesses many scales of motion*, Tellus.
- J. C. Sprott (2003), *Chaos and Time-Series Analysis*, Oxford University Press.
- F. Zhang et al. (2019), *What is the predictability limit of midlatitude weather?*, J. Atmos. Sci.

---

Bilal Ashraf · Master's Degree in Mathematical Engineering, Université Côte d'Azur
