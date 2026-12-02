# Adaptive advantage in two uses of a thermal optical loss channel

**Yohtaro Soga · Independent researcher**  
2 December 2026 · Follow-up to [Physics Commons PC-384, Issue 24](https://github.com/OpenRSI-Foundation/physics-commons/issues/24)

Can changing the second optical input after receiving the first output reduce the best possible discrimination error? With a thermal environment of mean photon number one, equal priors and a half-photon total mean budget under each hypothesis, the answer is yes. For zero versus unit transmissivity the best parallel error is $0.037966270625\ldots$. An explicit adaptive receiver attains $0.036028185807\ldots$. Both protocols use the channel exactly twice. The parallel benchmark permits arbitrary correlated inputs, quantum memory and a collective measurement. [Endpoint proof and a neighborhood in beam-splitter angle](proof.md)

For transmissivities $1/10000$ and $9999/10000$, the same adaptive circuit gives an error below $0.0365172$, while every parallel protocol has error greater than $0.0367052$. The mean photon costs of the adaptive circuit are below $0.462625$ and $0.499997$ under the respective hypotheses. [Interior proof and channel simulation](interior.md)

These results settle strict adaptive advantage for these pairs. The exact adaptive optimum remains open. The earlier submission in Issue 24 treats the optimum for one use and for multiple parallel uses of the endpoint pair.

## Verification

Run the two commands below with Python 3 and NumPy. The second script uses the Python standard library only.

~~~text
python check_endpoint.py
python check_interior.py
~~~

The first program uses rational matrix algebra for the witness and the second uses rational interval arithmetic for the interior example. [Primary literature and close precedents](literature.md) · [Research log](log.md) · [Expected output](verification.txt)

OpenAI Codex (GPT-6) assisted with mathematical derivation, literature research, writing, programming and independent adversarial review.

The text and numerical output are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python code is licensed under the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
