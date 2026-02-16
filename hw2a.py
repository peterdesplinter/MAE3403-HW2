
# This code is my own work. I used ChatGPT for guidance on formatting and calling functions.



from NumericalMethods import Probability, GPDF


def main():
    # 1) P(x<105 | N(100,12.5))
    p1 = Probability(GPDF, (100.0, 12.5), 105.0, GT=False)
    print(f"P(x<{105.00:.2f}|N({100.0:.0f},{12.5}))={p1:.2f}")

    # 2) P(x>mu+2sig | N(100,3))  -> c = 100 + 2*3 = 106
    mu = 100.0
    sig = 3.0
    c = mu + 2.0 * sig
    p2 = Probability(GPDF, (mu, sig), c, GT=True)
    print(f"P(x>{c:.2f}|N({mu:.0f},{sig:.0f}))={p2:.2f}")


if __name__ == "__main__":
    main()


if __name__ == "__main__":
    main()