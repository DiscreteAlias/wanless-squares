// Exhaust the signed trace identity and the outside-column lower bound.
#include <cassert>
#include <iostream>

struct Matrix {
    int v[3][3]{};
};

Matrix decode(int n) {
    Matrix a;
    for (auto &row : a.v) for (int &x : row) {
        x = n & 1;
        n >>= 1;
    }
    return a;
}

Matrix sub(Matrix a, Matrix b) {
    for (int i=0; i<3; i++) for (int j=0; j<3; j++)
        a.v[i][j] -= b.v[i][j];
    return a;
}

Matrix trans(Matrix a) {
    Matrix b;
    for (int i=0; i<3; i++) for (int j=0; j<3; j++)
        b.v[i][j] = a.v[j][i];
    return b;
}

Matrix mul(Matrix a, Matrix b) {
    Matrix c;
    for (int i=0; i<3; i++) for (int j=0; j<3; j++) for (int k=0; k<3; k++)
        c.v[i][j] += a.v[i][k]*b.v[k][j];
    return c;
}

int inner(Matrix a, Matrix b) {
    int p = 0;
    for (int i=0; i<3; i++) for (int j=0; j<3; j++)
        p += a.v[i][j]*b.v[i][j];
    return p;
}

int direct(Matrix a) {
    int t = 0;
    for (int i=0; i<3; i++) for (int j=0; j<3; j++)
        for (int k=0; k<3; k++) for (int l=0; l<3; l++)
            t += a.v[i][j]*a.v[k][j]*a.v[k][l]*a.v[i][l];
    return t;
}

// The outside square is first in this ordering. The change may have either
// sign at a position but must raise every outside line by the same amount.
bool outside(Matrix a, Matrix v, Matrix cross, Matrix diff, int s, int gap) {
    int inc = -4, edges = 0, total = 0, second = 0;
    for (int i=0; i<3; i++) {
        int row = 0, col = 0;
        for (int j=0; j<3; j++) {
            if ((i>=s || j>=s) && v.v[i][j]) return false;
            if (i<s && j<s) {
                edges += a.v[i][j];
                total += cross.v[i][j];
                second += diff.v[i][j];
            }
            row += v.v[i][j];
            col += v.v[j][i];
        }
        if (i<s) {
            if (i==0) inc = row;
            if (row!=inc || col!=inc) return false;
        }
    }
    if (inc<=0) return false;
    assert(total == inc*edges);
    assert(second == 2*inc*edges + s*inc*inc);
    assert(s*s*gap >= 2*total*total + second*second);
    return true;
}

int main() {
    int all = 0, mixed = 0, changes = 0;
    for (int u=0; u<512; u++) for (int m=0; m<512; m++) {
        Matrix a = decode(u), b = decode(m), v = sub(b,a);
        Matrix gram = mul(a,trans(a)), cross = mul(trans(a),v);
        Matrix diff = sub(mul(b,trans(b)),gram);
        int gap = direct(b)-direct(a)-4*inner(mul(gram,a),v);
        assert(gap == 2*inner(cross,cross)+inner(diff,diff));
        all++;
        if ((u & ~m) && (m & ~u)) mixed++;
        for (int s=1; s<=3; s++) changes += outside(a,v,cross,diff,s,gap);
    }
    assert(all==262144 && mixed==223290 && changes==1127);
    std::cout << all << " pairs, " << mixed << " with both signs, "
              << changes << " outside extensions\n";
}
