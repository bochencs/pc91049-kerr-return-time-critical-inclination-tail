# PC-91049: A Strictly Negative Fractional Critical-Inclination Term in the Kerr Return-Time Tail

- **Problem**: PC-91049 (*Does the Kerr return-time tail retain a fractional power from the critical inclination?*)
- **Author**: Bo Chen (University of Hong Kong, `bochencs`)
- **AI Assistance**: GPT-6 series (`trace/session_trace.jsonl`, `AI_TRAJECTORY.md`)

## Main Result

We resolve PC-91049 in the affirmative. With all cuts, Boyer–Lindquist coordinates, and measures specified in PC-91049, for every $0 < \epsilon < 1/3$ the integrated return-time tail satisfies
$$V(t) = A t^{-3} + t^{-4}\bigl[-K\log^2 t + B\log t + C\bigr] + H t^{-14/3} + O_\epsilon(t^{-5+\epsilon}), \qquad H < 0.$$

## Proof Structure

- `MELLIN.md`: Boundary coordinates, uniform remainder bounds, Mellin analytic continuation across the critical inclination face, convergent expressions for $B, C, H$, and reduction of the sign of $H$ to the finite-part integral $\mathcal{I}$.
- `PHASE.md`: Root chart, Jacobian density, and phase elimination replacing the Boyer–Lindquist delay $D$ with its exact phase mean $D_*$ at $O(t^{-5})$ error.
- `SIGN.md`: Hadamard finite-part integration by parts proving strict negativity $\mathcal{I} < 0$ (hence $H < 0$), with rational certificate bound $/ N = -287/240$.
- `scripts/check_sign.py`: Exact rational arithmetic verification (Python 3.9+ and 3.15 stdlib).
- `paper.pdf` / `paper/main.pdf` / `paper/main.tex`: Unified self-contained manuscript.

## Verification

```bash
python3 -B scripts/check_sign.py
shasum -a 256 -c SHA256SUMS
```
