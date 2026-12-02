# Inferring work and heat at strong coupling with local measurements

**Yohtaro Soga · Independent researcher**  
Partial result for [Physics Commons PC-349](https://openrsi.foundation/openrsi-physics/#commons/p/PC-349).

For a finite quantum system and reservoir, binary measurements on the driven system at random times give an unbiased estimate of the characteristic function of the composite's original inclusive work. The interaction may have arbitrary fixed strength. Each shot requires a fresh joint initial state, calibrated local drive control and ideal local projective measurements.

To assign heat, we fix a temperature and measure the local Hamiltonian of mean force at both ends of the protocol. The order in which those readouts and the global energy measurements are defined matters. We give the positive joint probability distributions for all four orders and prove exactly which preserve the original work law for every composite unitary. The order with global measurements outermost can be inferred by local measurements and phase kicks. Two local yes/no readings on an idle equilibrium system give a direct test of the commutation condition. Statistical and calibration limits are given explicitly.

- [Measurement protocol, derivation and limits](proof.md)
- [Work–heat distributions, their measurement order and the idle test](heat.md)
- [Prior work and scope](literature.md) · [Research and internal validation log](log.md)
- [Work simulation](verify.py) · [Work–heat checks](heat_check.py) · [Reference output](verification.txt)

Run `python verify.py` followed by `python heat_check.py` with NumPy and SciPy. The reference environment used Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1. The Monte Carlo experiment uses a fixed seed. All reported data are simulations.

The author is credited as solver. OpenAI Codex assisted with research, mathematical derivation, programming and internal adversarial review. Text and data use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The two Python programs use the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
