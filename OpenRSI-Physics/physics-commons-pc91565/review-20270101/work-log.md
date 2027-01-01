# PC-91565 · Review of the sharp bound

1 January 2027 UTC. Targeted internal review with OpenAI Codex (GPT-6 family) of [#16008](https://github.com/OpenRSI-Foundation/physics-commons/issues/16008). The supplement explains the already submitted result. It makes no new priority claim.

I matched the local text and programs with GitHub at the following fixed revisions.

- [Zhang and Cui, response identity](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md), blob d73755a20b91a4c3871aa0c829159530eac515e8.
- [Soga, #15806](https://github.com/gawakkyu0603-bit/physics/blob/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565/solution.md), blob 36a1fff54c09e5ad26ad5e15970be8dd117947cf.
- [Soga, #16008](https://github.com/gawakkyu0603-bit/physics/tree/90aa295f19d1a0ceb0d568f1d4ccf083b4a2be85/OpenRSI-Physics/physics-commons-pc91565/sharp-constant), proof 9ce97a80e9d13902702343f6842bbf9b959a9be1, contact.py 81f4ee196d9e69b90a84da9d3484b5b58fb48b45 and audit_contact.py 8f0dfc8b9d4df6ec2a8bba45b547a79260bc3593.

[The supplement](supplement.md) derives recurrence by row generating functions, gives the killed-chain telescoping argument, takes limits in the discounted quadratic forms and separates the vector and integration-variable notation. It retains the physical energy normalization of Zhang and Cui and the compact-interval proof of #16008.

Run the standard-library command below for the new finite tests. [The output](check_supplement_output.txt) was identical with and without optimization on CPython 3.14.11 on Windows.

~~~text
python -I -B check_supplement.py
~~~

The code compares 405 kernel coefficients with polynomial integrals and 64 Gram entries with the diagonal formula. It checks the rational endpoint estimates, including a determinant margin greater than 0.0138. Recurrence and absolute convergence are proved analytically.

For the original compact certificates use the linked #16008 folder with python-flint 0.9.0. I reran both unchanged scripts on CPython 3.14.11 with that library using runpy and the existing local library path. The original outputs matched after newline normalization, including the main 7,061 boxes and 2,106,930 terms and the second 2,811 boxes and 940,041 terms. A standard installation can run them as follows.

~~~text
python -I -B contact.py
python -I -B audit_contact.py
~~~

The result concerns strict separations and fixed positive charges. These checks neither extend the model to physical contact nor constitute a formal proof of the infinite series arguments.
