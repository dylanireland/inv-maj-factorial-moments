# The mixed moments of the inversion number and the major index on words are polynomials

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10730](https://hexagonmath.org/2612.10730).

There are two classical ways to measure how far a word is from alphabetical order. In 2013 M. Thiel noticed on
the computer that all averages that describe how the two numbers depend on each other seem to be polynomials in the
numbers of the single letters, but could not prove it [1]. The paper in this repository, [paper.tex](paper.tex),
proves it.

## The two numbers

Take a word whose letters are numbers. An inversion is a pair of places where the greater letter comes first. The
inversion number, inv, counts all inversions. The major index, maj, is the sum of all places x such that the letter at
place x is greater than the next one.

The six words with two letters 1 and two letters 2:

| word | 1122 | 1212 | 1221 | 2112 | 2121 | 2211 |
| --- | --- | --- | --- | --- | --- | --- |
| inv | 0 | 1 | 2 | 2 | 3 | 4 |
| maj | 0 | 2 | 3 | 1 | 4 | 2 |

Both numbers have the mean 2. P. A. MacMahon showed in 1913 that they have the same distribution for all words with
given numbers of letters: here both take the values 0, 1, 2, 2, 3, 4.

## The question and the answer

Take all words with a letters 1 and b letters 2, and let mu be the mean of inv, which is also the mean of maj. The
average of (inv - mu)(maj - mu) tells whether the two numbers tend to be large at the same time. In the table it is 1.
In general it is

    a b (b - a + 3) / 12.

This is a polynomial in a and b. The same question can be asked for the average of (inv - mu)^r (maj - mu)^s with any
exponents r and s, for any number of different letters, and for the words that end with a given letter. Thiel proved that all these
averages are fractions of two polynomials, and found on the computer that the denominators seem to cancel.

The paper shows that this is always so. The average for the exponents r and s is a polynomial of degree at most
3(r+s)/2 in the numbers of the letters. If r+s is even and there are at least two different letters, it has exactly
this degree. The terms of highest degree are the moments of a normal distribution (a bell curve in two dimensions). This
gives another proof of the theorem in [1], which says that inv and maj are close to such a distribution for long words.

For words with letters 1, 2, ..., d that occur a_1, a_2, ..., a_d times, the average of (inv - mu)(maj - mu) is the sum
of a_j a_k (a_k - a_j + 3) / 12 over all pairs j < k. The paper has a table with all averages for two letters and r+s up
to 4.

## The idea of the proof

Delete the last letter of a word. Both numbers change in a simple way, and this gives a recurrence for the averages.
It contains a division by the length N of the word, and this is where denominators can come from. One has to see
that what is divided is a multiple of N, as a polynomial. The trick is to measure all words from the same mean mu,
although the words with a given last letter have another mean. Then the recurrence becomes very simple if one puts
N = 0, and one can read off that the polynomial is 0 there. So it can be divided by N.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about 15 seconds. The last line has to be
CONFIRMED. The program knows only the definitions of the two numbers. It lists all words with 2, 3 and 4 letters up to
the lengths 12, 9 and 8, finds the polynomials from the averages of the short words, and tests them on all longer
words, for r+s up to 4. It also tests the formulas and tables of the paper.

    python3 second_check.py

This takes about ten seconds. It shares no code with the first program. It carries out the construction of the proof
with exact polynomials, and compares the results with the averages for words of up to 18 letters. Both programs run on
GitHub after every change.

That the statements hold for all words rests on the proofs in the paper, not on the programs.

## What was known, and what is open

- For words in which every letter occurs once (permutations), A. Baxter and D. Zeilberger showed that the averages are
  polynomials in the number of letters [2]. For one of the two numbers alone, polynomials follow from a product formula,
  see [3].
- For words, Thiel proved that the averages are rational functions with a known denominator, and found their limits [1].
- Thiel's argument sorts the words into finitely many classes. Each class gives a fraction, and only the sum is a
  polynomial. A direct explanation for this is not known.

How the work was made is stated in the Acknowledgments of the paper.

1. M. Thiel, [The inversion number and the major index are asymptotically jointly normally distributed on
   words](https://arxiv.org/abs/1302.6708), *Combinatorics, Probability and Computing* 25 (2016), 470-483. The text of
   the journal version was not available.
2. A. Baxter and D. Zeilberger, [The number of inversions and the major index of permutations are asymptotically
   joint-independently normal](https://arxiv.org/abs/1004.1160), preprint, second edition, 2011.
3. E. R. Canfield, S. Janson and D. Zeilberger, [The Mahonian probability distribution on words is asymptotically
   normal](https://arxiv.org/abs/0908.2089), *Advances in Applied Mathematics* 46 (2011), 109-124.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
