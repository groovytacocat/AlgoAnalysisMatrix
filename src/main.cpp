#include <iostream>
#include <vector>
#include <cmath>
#include <chrono>
#include <iomanip>
#include "matrix.h"

using namespace std;

int main() {
    vector<int> dims = {2, 4, 8, 16, 32, 64, 128, 256, 512, 1024};

    for (int dim : dims) {
        cout << "Dimension: " << dim << " x " << dim << endl;
        Matrix A(dim, vector<int>(dim));
        Matrix B(dim, vector<int>(dim));
        Matrix C(dim, vector<int>(dim));
        Matrix D(dim, vector<int>(dim));

        fill_matrix(A, dim);
        fill_matrix(B, dim);

        auto start = chrono::high_resolution_clock::now();
        mat_mul_rec(A, B, C, dim);
        auto end = chrono::high_resolution_clock::now();

        chrono::duration<double> elapsed  = end - start;
        double                   rec_time = elapsed.count();

        cout << "Recursive Time: " << fixed << setprecision(10) << rec_time << " seconds"
             << endl;

        if (dim <= 64) {
            STRAS_CAP = 1;
        } else {
            STRAS_CAP = 64;
        }

        start = chrono::high_resolution_clock::now();
        strassen(A, B, D, dim);
        end = chrono::high_resolution_clock::now();

        elapsed = end - start;

        double stras_time = elapsed.count();

        cout << "Strassens Time: " << fixed << setprecision(10) << stras_time
             << " seconds" << endl;
        cout << "-----------------------------------" << endl << endl;
    }

    return 0;
}
