"""Adding salaries without telling anybody what you earn.

Three people split their salaries into shares and hand one share to each other.
Everyone adds up the shares received. The sums are shares of the total, because
adding polynomials adds their values at x = 0. Only the total is reconstructed.

Run: python example.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from implementation.lagrange_evaluation import generate_shares, reconstruct_secret


def main() -> None:
    prime = 2**31 - 1  # larger than any possible total
    salaries = {"Ada": 5200, "Ben": 4100, "Cleo": 6900}

    # One polynomial of degree 2 per person; person number x receives the value at x.
    shares = {name: generate_shares(salary, 3, 3, prime) for name, salary in salaries.items()}
    print("shares sent out (random, different in every run):")
    for name, sent in shares.items():
        print(f"  {name:<5}" + "".join(f"{y:>12}" for _, y in sent))

    sums = [(x, sum(sent[x - 1][1] for sent in shares.values()) % prime) for x in (1, 2, 3)]
    print("sums  " + "".join(f" {y:>11}" for _, y in sums))
    print(f"\ntotal reconstructed from the sums: {reconstruct_secret(sums, prime)}")
    print(f"true total                       : {sum(salaries.values())}")
    print(f"with two of the three sums       : {reconstruct_secret(sums[:2], prime)} (meaningless)")


if __name__ == "__main__":
    main()
