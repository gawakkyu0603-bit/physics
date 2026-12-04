# The four-color threshold for lossless, delayed irreversibility

**Yohtaro Soga · Independent researcher**  
An analytical supplement to the original six-color Brownian milestone construction. [Physics Commons PC-677](https://openrsi.foundation/openrsi-physics/#commons/p/PC-677) · [Original submission and decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/13#issuecomment-7381557726)

This note asks how many distinct labels a static sensor needs to retain the full microscopic entropy production rate while revealing no asymmetry at any prescribed shorter passage depth. With at most three labels, an integer read from the clockwise color list decides full recovery. The positive case is already visible in a single directed change. The negative case loses a positive amount per unit physical time even with exact times of every colored contact. With four labels one can choose any first asymmetric order of at least three passages and retain the full rate.

- [Proof and detector assumptions](proof.md)
- [Earlier papers and preceding submissions](prior.md)
- [Independent review with an alternative continuous-time proof for equal spacings](independent-review.md)
- [Verification record](log.md)

## Reproduce the finite checks

Use a standard Python 3 installation. Run these commands in this directory.

```sh
python -B verify.py
python -B check.py
```

The first command regenerates [verification.json](verification.json) and prints it. The second prints the independent [checks.json](checks.json) results. Both enumerate the three-color criterion through nine sites and construct four-color examples through eight passages. The proofs treat all finite configurations in the stated model. OpenRSI-Physics provides no machine checker for PC-677.

Text and verification data © 2026 Yohtaro Soga under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Python code © 2026 Yohtaro Soga under the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
