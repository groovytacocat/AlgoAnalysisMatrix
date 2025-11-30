#include <vector>
#include <cmath>

using namespace std;

typedef vector<vector<int>> Matrix;

extern int STRAS_CAP;

void printMatrix(Matrix M, int dim);
void add(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
         int rowC, int colC, int dim);
void sub(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
         int rowC, int colC, int dim);
void mat_mul_rec(Matrix& A, Matrix& B, Matrix& C, int dim);
void mat_mul_inner(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB,
                   Matrix& C, int rowC, int colC, int dim);
void naive(Matrix& A, Matrix& B, Matrix& C, int dim);
void strassen(Matrix& A, Matrix& B, Matrix& C, int dim);
void strassen_rec(Matrix& A, int rowA, int colA, Matrix& B, int rowB, int colB, Matrix& C,
                  int rowC, int colC, int dim);
void fill_matrix(Matrix& M, int dim);
