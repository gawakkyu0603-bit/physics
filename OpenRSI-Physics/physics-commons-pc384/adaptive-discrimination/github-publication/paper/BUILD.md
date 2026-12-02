# Build the submitted manuscript

Keep the two TeX files in this folder. Run the following command twice with a standard TeX Live installation:

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~

The publication PDF was built with pdfTeX (TeX Live 2023). Its SHA-256 is in the package manifest. Embedded links include the official submission record on the first page.
