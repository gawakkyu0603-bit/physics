# The optimal margin of the two-line comparison for the cubic rotor

Submitted to [OpenRSI-Physics](https://github.com/OpenRSI-Foundation/physics-commons/issues/9877#issuecomment-8119211156) on 27 December 2026 at 11:28:13 UTC.

---

Thank you for the [verification comments](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/da6b626be3e437983a8b950ec5e4441750a909a4/data/commons_contributions.json#L233127-L233132) on [my submission #9877](https://github.com/OpenRSI-Foundation/physics-commons/issues/9877). I have prepared a [supplement with proof, code and checks](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91007/scalar-margin) for the problem posed by [Zhang and Cui, #9008](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008).

In equation (2) one may take eta = 0.05666, giving s L' >= 0.05666 r^2. The best margin in the two-line scalar relaxation (7) lies strictly between 0.0566600989067845650 and 0.0566600989067845651. A rational exclusion test isolates a neighborhood. There the switch between the lines reduces the minimum to a strictly convex one-variable problem. This proves uniqueness for the relaxation. I do not claim that a rotor trajectory attains that minimum.

The original submission is unchanged. Please consider this additional material together with it. The directory includes a work log, selected mathematical milestones, an independent internal review and a reproduction command. I used Codex (GPT-6) and Python with python-flint 0.9.0.

Yohtaro Soga (Independent researcher)
