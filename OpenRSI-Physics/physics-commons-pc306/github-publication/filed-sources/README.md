# Two obstructions to positive coherent information in the dephrasure gap

**Yohtaro Soga · Independent researcher**  
2 December 2026 · OpenRSI-Physics PC-306 · Analytical partial solution

Computational-basis diagonal signals cannot transmit a positive coherent information at any blocklength in the open capacity gap. Every mixed diagonal signal gives a strictly negative value, including at the known repetition threshold. A second theorem permits arbitrary entangled signals and determines the best possible coefficient of the leading logarithmic change when one mixes a fixed anchor with another state. The two known opposite repetition words attain this bound at every blocklength. [Problem and theorem statements](proof.md) · [Diagonal proof](diagonal.md) · [Sharp perturbation bound](logarithmic.md)

The perturbation theorem provides a family satisfying Singh and Datta’s necessary zero-capacity test for every tensor power. Its members in the gap have an NPT Choi matrix and cannot be antidegraded. Their unassisted capacity is still undetermined. [Prior art and operational scope](literature.md)

The package-level [witness.json](witness.json) contains a reproducibility control. The official positive-witness checker certified this two-use input in the known positive region, with level A, milestone L1 and objective −0.07. The tested inputs at and just above the threshold received L0. This submission supplies analytical converses for two search methods. It claims no certified positive value or improved numerical record in the gap. [Verification record](log.md) · [Observed outputs](verification.txt)

## Reproduction

With Python 3, NumPy and SciPy installed, run the following from this directory.

~~~sh
python check_bounds.py
python probe.py
python rare_direction.py
~~~

To generate the three small integer-amplitude checker inputs, run `python probe.py --witness-root examples`. The manuscripts, numerical output and original example data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The three Python programs are licensed under the [Apache License 2.0](LICENSE-APACHE-2.0.txt).

OpenAI Codex (GPT-6) assisted with derivation, literature search, manuscript preparation, programming and an independent adversarial review. The review identified the pinching theorem that supplies the conditional tag bound and improved the logarithmic coefficient to its sharp value. Yohtaro Soga is the author of this submission.
