## Prime-power dimensions

Run the independent verifier with Python 3.10 or later and assertions enabled.

    python3 primepowers.py check pp.csv

It reconstructs the coverage argument, including all interval tests, and verifies each derivative collision with direct polynomial arithmetic. It uses only the standard library.

To regenerate the certificates, use a C++20 compiler on x86-64 with PCLMULQDQ. The optional fast solver handles the 54 largest cases by semilinear composition. For the other cases the search solves a binary linear system. Run the commands in this directory.

    python3 primepowers.py jobs > ppjobs
    g++ -O3 -march=native -std=c++20 ppfind.cpp -o ppfind
    g++ -O3 -march=native -std=c++20 fast3.cpp -o fast3
    awk '$2!=19683' ppjobs | ./ppfind > rest.csv
    awk '$2==19683' ppjobs | ./fast3 > fast.csv
    python3 joinpp.py ppjobs rest.csv fast.csv > regenerated.csv
    python3 primepowers.py check regenerated.csv
    cmp pp.csv regenerated.csv

The full verifier checks 3,942 certificates, with largest dimension 19,683. The columns are p, n, b, c, k, y. The prime-power section of the note defines the period encoding. The C++ generators are independent of the verification process.

