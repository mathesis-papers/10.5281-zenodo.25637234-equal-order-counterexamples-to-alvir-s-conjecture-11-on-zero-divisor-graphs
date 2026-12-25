Equal-order counterexamples to Alvir's Conjecture 11 on zero-divisor graphs, and degree reconstruction of finite reduced rings extending Anderson, Frazier, Lauve and Livingston's Theorem 4.1
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Run tectonic note.tex with Tectonic 0.17.0 or pdflatex note.tex twice.
The bibliography is inline. The output is note.pdf.

Run python3 check.py with standard Python 3.9 or later, assertions enabled.
The script uses integer arithmetic and the standard library. It computes
annihilators and zero products in six small rings, including all diagonal
pairs, and enumerates tuples in each five-field block by support.

For t = 1 through 5 the script enumerates all possible prime power multisets
from the order and regular count, with no restriction on the number of
factors. The totals are 2, 5, 8, 13 and 18. It checks the classification,
the full degree set criterion and reconstruction from selected degree
multiplicities. For Example 4 it compares 108 pairs at p = 3, 5, 7 and
2 <= m <= 12. The general arguments are in the note.

SHA-256 of the console output with LF line endings
0aca6bb35682dfa0e71768d9fd409719b6232bf9cc045da1b53b112c190a6e01
