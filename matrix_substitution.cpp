#include <bits/stdc++.h>
#include "nlohmann/json.hpp"
using json = nlohmann::json;
using namespace std;

// Function to convert string from base `base` to decimal integer
long long convertToDecimal(const string &value, int base) {
    long long result = 0;
    for (char c : value) {
        int digit;
        if (isdigit(c)) digit = c - '0';
        else digit = tolower(c) - 'a' + 10;
        result = result * base + digit;
    }
    return result;
}

// Gaussian elimination for solving system of equations
vector<double> gaussianElimination(vector<vector<double>> A, vector<double> b) {
    int n = A.size();
    for (int i = 0; i < n; i++) {
        // Pivot
        int maxRow = i;
        for (int k = i + 1; k < n; k++)
            if (fabs(A[k][i]) > fabs(A[maxRow][i]))
                maxRow = k;

        swap(A[i], A[maxRow]);
        swap(b[i], b[maxRow]);

        // Normalize pivot row
        double pivot = A[i][i];
        for (int j = i; j < n; j++) A[i][j] /= pivot;
        b[i] /= pivot;

        // Eliminate below
        for (int k = i + 1; k < n; k++) {
            double factor = A[k][i];
            for (int j = i; j < n; j++) A[k][j] -= factor * A[i][j];
            b[k] -= factor * b[i];
        }
    }

    // Back substitution
    vector<double> x(n);
    for (int i = n - 1; i >= 0; i--) {
        x[i] = b[i];
        for (int j = i + 1; j < n; j++)
            x[i] -= A[i][j] * x[j];
    }
    return x;
}

int main() {
    // Load JSON file dynamically
    ifstream file("data.json"); // Replace with your filename
    json j;
    file >> j;

    int n = j["keys"]["n"];
    int k = j["keys"]["k"];
    int degree = k - 1;

    vector<double> xs, ys;

    // Read first k points
    int count = 0;
    for (auto it = j.begin(); it != j.end(); ++it) {
        if (it.key() == "keys") continue;
        int x = stoi(it.key());
        int base = stoi(it.value()["base"].get<string>());
        string valueStr = it.value()["value"];
        long long y = convertToDecimal(valueStr, base);

        xs.push_back(x);
        ys.push_back(y);

        count++;
        if (count == k) break;
    }

    // Build matrix for solving polynomial coefficients
    vector<vector<double>> A(k, vector<double>(k));
    for (int i = 0; i < k; i++) {
        double val = 1;
        for (int j = degree; j >= 0; j--) {
            A[i][degree - j] = pow(xs[i], j);
        }
    }

    // Solve system
    vector<double> coeffs = gaussianElimination(A, ys);

    // Constant term is last element in coeffs
    cout << fixed << setprecision(0);
    cout << coeffs.back() << endl;

    return 0;
}
