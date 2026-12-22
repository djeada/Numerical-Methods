# Checksum Algorithms

A checksum is a small number computed from a larger piece of data and sent or stored along with it. The receiver repeats the calculation. If the two numbers differ, something changed on the way. If they agree, the data are *probably* intact, and this note is largely about that word.

Any fixed-size checksum must miss some errors. A 32-bit value has about four billion possibilities, and there are far more messages than that, so many messages share each value. A good design cannot avoid collisions, but it can arrange that the *likely* accidents, such as a mistyped digit, two swapped bytes or a burst of noise on a cable, never cause one.

We look at four algorithms in order of growing strength: Luhn, Fletcher-16, Adler-32 and CRC-32. All of them guard against accidents only. None protects against a person who changes the data on purpose, as the last section shows.

## Luhn: catching typing mistakes

The last digit of a payment card number is not part of the account. It is chosen so that a weighted digit sum is divisible by 10. Starting from the right, leave the check digit alone, double the next digit, leave the next, and so on. If doubling gives more than 9, subtract 9.

For the number $7992739871\thinspace3$, reading from right to left:

| Digit | $3$ | $1$ | $7$ | $8$ | $9$ | $3$ | $7$ | $2$ | $9$ | $9$ | $7$ |
| --- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |
| Doubled? | | yes | | yes | | yes | | yes | | yes | |
| Contribution | $3$ | $2$ | $7$ | $7$ | $9$ | $6$ | $7$ | $4$ | $9$ | $9$ | $7$ |

The contributions add up to $70$, a multiple of 10, so the number passes. To *create* the check digit, compute the sum $S$ of the other contributions, here $67$, and take $c=(10-S\bmod10)\bmod10=3$.

Why the doubling? Without it, the sum would not change when two digits trade places. Write the doubling rule as

```math
T(d)=\begin{cases}2d,&d\le4,\\2d-9,&d\ge5,\end{cases}
\qquad
\begin{array}{c|cccccccccc}
d&0&1&2&3&4&5&6&7&8&9\\\hline
T(d)&0&2&4&6&8&1&3&5&7&9
\end{array}
```

Every digit appears exactly once in the bottom row. Changing one digit therefore always changes its contribution by something between $1$ and $9$, which cannot be a multiple of 10. *Every single-digit mistake is detected.*

For a swap of neighbours $a$ and $b$, the sum changes from $T(a)+b$ to $a+T(b)$. The swap goes unnoticed when $T(a)-a$ and $T(b)-b$ are equal modulo 10. The values of $T(d)-d$ modulo 10 for $d=0,\dots,9$ are $0,1,2,3,4,6,7,8,9,0$. Only $0$ and $9$ share a value.

![Grid of all neighbouring digit pairs: Luhn detects every swap except 09 and 90](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/checksum_luhn_swaps.svg)

Each square was obtained by swapping two digits in a valid number and asking the repository's validator. Of the 90 possible swaps, 88 are caught. A number that passes has a consistent check digit, nothing more; it may never have been issued.

## Two running sums: Fletcher and Adler

For bytes, the simplest checksum adds them all up. It ignores order: "PAY 1300" and "PAY 3100" have the same sum. Fletcher's idea is to keep a second sum that adds up the successive values of the first. For each byte $b$,

$$
S_1\leftarrow(S_1+b)\bmod255,\qquad S_2\leftarrow(S_2+S_1)\bmod255,
$$

starting from zero, and the 16-bit result is $256\thinspace S_2+S_1$. Take the bytes $1,2,3$:

| Byte | $S_1$ | $S_2$ |
| --: | --: | --: |
| $1$ | $1$ | $1$ |
| $2$ | $3$ | $4$ |
| $3$ | $6$ | $10$ |

The checksum is $256\cdot10+6$, or `0x0A06`. In the order $1,3,2$ the first sum still ends at $6$ but the second ends at $11$. To see why order matters, count how often each byte enters $S_2$. The first byte is included in all $n$ partial sums, the last in only one, so

```math
S_2=\bigl(n\,b_1+(n-1)\,b_2+\cdots+1\cdot b_n\bigr)\bmod255.
```

$S_1$ is a sum and $S_2$ a *weighted* sum. An error escapes only if it fools both. That happens, for example, with the changes $+1,-2,+1$ on three neighbouring bytes. The plain sum changes by $1-2+1=0$, and the weighted sum by $w-2(w-1)+(w-2)=0$ for any weight $w$. This is not an exotic pattern. It turns

$$
\text{PAY 1300}\quad\text{into}\quad\text{PAY 2110},
$$

and both have the Fletcher-16 value `0xF2CF`. There is a second blind spot: modulo 255 the bytes `0x00` and `0xFF` are the same number, so a block of zeros replaced by ones goes unnoticed.

**Adler-32** keeps the structure and changes the constants. The modulus becomes $65521$, the largest prime below $2^{16}$, and the first sum starts at $A=1$. The result is $65536\thinspace B+A$. Because a byte is always far below the modulus, `0x00` and `0xFF` are now distinct. For "Wikipedia" the sums evolve as follows:

| | W | i | k | i | p | e | d | i | a |
| --- | --: | --: | --: | --: | --: | --: | --: | --: | --: |
| byte | $87$ | $105$ | $107$ | $105$ | $112$ | $101$ | $100$ | $105$ | $97$ |
| $A$ | $88$ | $193$ | $300$ | $405$ | $517$ | $618$ | $718$ | $823$ | $920$ |
| $B$ | $88$ | $281$ | $581$ | $986$ | $1503$ | $2121$ | $2839$ | $3662$ | $4582$ |

The checksum is $4582\cdot65536+920$, or `0x11E60398`. Neither sum ever reached the modulus, and that reveals a weakness for short messages: most of the 32 bits are not really used.

![Adler-32 values of 600 random 20-letter messages fill a tiny patch, CRC-32 values fill the whole square](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/checksum_short_messages.svg)

Each dot is one message of 20 random lower-case letters, with the lower half of its checksum plotted against the upper half. For such messages $A$ cannot exceed $1+20\cdot122=2441$, and $B$ is confined just as tightly. All 600 Adler values share one small patch, while CRC-32 spreads its values over the whole square. The more crowded the values, the likelier an accidental match. The definition used here is that of [RFC 1950](https://www.rfc-editor.org/rfc/rfc1950).

## CRC: a remainder instead of a sum

A cyclic redundancy check treats the message as one huge number, divides it by a fixed number, and keeps the remainder. The arithmetic is unusual. Bits are coefficients of a polynomial, and they are added without carries, so that addition and subtraction are both the XOR operation. The pattern $1011$ stands for $x^3+x+1$.

With a generator $G$ of degree $r$, append $r$ zeros to the message $M$ (multiply it by $x^r$), divide by $G$, and let $R$ be the remainder:

```math
M(x)\,x^r=Q(x)\,G(x)+R(x).
```

Now transmit $M(x)x^r+R(x)$, that is, put the remainder where the zeros were. Since adding $R$ is the same as subtracting it, the transmitted polynomial is exactly divisible by $G$. The receiver divides, and expects remainder zero.

### A CRC by hand

Let $M=1101$ and $G=1011$, so $r=3$. Work from the left. Wherever the leading bit is 1, XOR the generator underneath it:

```text
1101 000      message with three zeros appended
1011
----
0110 000
 101 1
 --------
0011 100
  10 11
  -------
0001 010
   1 011
   ------
0000 001      remainder 001
```

The transmitted word is $1101\thinspace001$. Suppose noise flips the third bit, giving $1111\thinspace001$. Repeating the division leaves the remainder $110$. It is not zero, so the error is found.

### Which errors are caught?

Describe the damage by a polynomial $E$ with a 1 at every flipped bit. The receiver divides $T+E$, where $T$ is a multiple of $G$. The remainder is that of $E$ alone, which gives a clean criterion: an error is missed exactly when $E$ is a multiple of $G$. Several guarantees follow, for any generator with at least two terms whose last bit is 1.

- One flipped bit is $E=x^i$. A single power of $x$ is not a multiple of such a $G$, so it is always caught.
- A burst confined to $r$ consecutive bits is $E=x^iB(x)$ with $B$ of degree below $r$. $G$ has no factor $x$ and is of higher degree than $B$, so it cannot divide $E$. Every burst up to 32 bits is caught by a 32-bit CRC.
- Of all other damage, about one pattern in $2^r$ is a multiple of $G$. For $r=32$ that is one in $4.3$ billion.

The missed errors are easy to construct. Adding $G$ itself to our word gives $1101001\oplus0001011=1100010$, which is also divisible by $G$. Three bits are wrong and the check passes.

### The CRC-32 in common use

CRC-32, found in Ethernet, gzip and PNG, uses the generator

```math
\begin{aligned}
G(x)={}&x^{32}+x^{26}+x^{23}+x^{22}+x^{16}+x^{12}+x^{11}+x^{10}\\
&+x^8+x^7+x^5+x^4+x^2+x+1.
\end{aligned}
```

It adds a few conventions to the plain division. Each byte is processed starting from its least significant bit. The 32-bit register starts as all ones, so that leading zero bytes are not ignored. The final value is inverted. Read in the reversed bit order, and without the leading term, $G$ becomes the constant `0xEDB88320`; the unreversed form is `0x04C11DB7`.

Two programs agree only if they agree on all of these conventions, and "CRC-32" with a different start value gives a different answer. The standard test is the text `123456789`, whose CRC-32 is `0xCBF43926`. The empty message gives zero. The byte order in which the result is stored is one more choice to check. [RFC 1952](https://www.rfc-editor.org/rfc/rfc1952) spells out the gzip version.

## Four methods, six accidents

To compare them, we damage random 64-byte messages in six ways, 300 times each, and count how often the damaged message still has the original checksum.

![Table of missed errors for a byte sum, Fletcher-16, Adler-32 and CRC-32 under six kinds of damage](https://github.com/djeada/Numerical-Methods/raw/refs/heads/master/notes/9_cryptography/resources/plots/checksum_blind_spots.svg)

Read it row by row. The byte sum misses every swap and every compensating change. Fletcher and Adler repair those but share the $+1,-2,+1$ blind spot, and only Fletcher confuses `0x00` with `0xFF`. CRC-32 misses none of the first five. The last row is the error made for it, a multiple of its generator, and it is missed every time. Every checksum has such a row. For CRC-32 it is a pattern that noise is very unlikely to produce.

## In code

The bit-by-bit loop below builds a table of all 256 byte remainders, and the second loop uses it to process a whole byte at a time:

```python
for byte in range(256):
    crc = byte
    for _ in range(8):
        crc = (crc >> 1) ^ polynomial if crc & 1 else crc >> 1
    table.append(crc)

crc = 0xFFFFFFFF
for byte in data:
    crc = table[(crc ^ byte) & 0xFF] ^ (crc >> 8)
return crc ^ 0xFFFFFFFF
```

The checksum functions for data accept `bytes`, not text, because the same characters can be encoded as different bytes. The table is rebuilt on every call, which keeps the code short; for real work use `zlib.crc32` and `zlib.adler32`, which return the same values.

- [Implementation](https://github.com/djeada/Numerical-Methods/blob/master/src/9_cryptography/checksum/implementation/checksum.py)
- [Notebook with experiments](https://github.com/djeada/Numerical-Methods/blob/master/src/9_cryptography/checksum/examples/example.ipynb)

## Choosing one, and what none of them does

Use Luhn for numbers that people type. Use CRC-32 for files and network packets; it is the best of the four at finding random damage. Adler-32 and Fletcher need only additions, and make sense where simplicity counts and messages are long enough. A checksum reports damage without repairing it. Repair takes an error-correcting code, such as Reed–Solomon.

Do not use any of them for security. Someone who changes the amount in "PAY 1300" simply recomputes the CRC and sends the new one along. Even when the checksum cannot be replaced, a CRC is so regular that extra bytes can be calculated to steer it to any desired value. To detect deliberate changes, use a message authentication code with a secret key, such as HMAC-SHA-256, or a digital signature.
