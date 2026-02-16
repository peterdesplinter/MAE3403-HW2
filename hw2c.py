
# This code is my own work. I used ChatGPT for guidance on setup and formatting.

import NumericalMethods as NM


def main():
    # System 1:
    # [ 3   1  -1 ] [x1] = [ 2 ]
    # [ 1   4   1 ] [x2]   [12 ]
    # [ 2   1   2 ] [x3]   [10 ]
    Aaug1 = [
        [3.0, 1.0, -1.0, 2.0],
        [1.0, 4.0,  1.0, 12.0],
        [2.0, 1.0,  2.0, 10.0],
    ]
    x0_1 = [0.0, 0.0, 0.0]
    sol1 = NM.GaussSeidel(Aaug1, x0_1, Niter=15)
    print("System 1 solution (x1, x2, x3) =", sol1)

    # System 2:
    # [ 1  -10   2   4 ] [x1] = [ 2 ]
    # [ 3    1   4  12 ] [x2]   [12 ]
    # [ 9    2   3   4 ] [x3]   [21 ]
    # [-1    2   7   3 ] [x4]   [37 ]
    Aaug2 = [
        [ 1.0, -10.0, 2.0,  4.0,  2.0],
        [ 3.0,   1.0, 4.0, 12.0, 12.0],
        [ 9.0,   2.0, 3.0,  4.0, 21.0],
        [-1.0,   2.0, 7.0,  3.0, 37.0],
    ]
    x0_2 = [0.0, 0.0, 0.0, 0.0]
    sol2 = NM.GaussSeidel(Aaug2, x0_2, Niter=15)
    print("System 2 solution (x1, x2, x3, x4) =", sol2)


if __name__ == "__main__":
    main()
