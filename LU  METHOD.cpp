#include <iostream>
#include <cmath>
using namespace std;

// Doubly Linked List for one row
struct Node {
    double value;
    Node* prev;
    Node* next;

    Node(double v = 0.0) : value(v), prev(nullptr), next(nullptr) {}
};

struct DoublyLinkedList {
    Node* head;
    Node* tail;
    int size;

    DoublyLinkedList() : head(nullptr), tail(nullptr), size(0) {}

    // Add a new element at the end
    void push_back(double v) {
        Node* node = new Node(v);
        if (!head) {
            head = tail = node;
        } else {
            tail->next = node;
            node->prev = tail;
            tail = node;
        }
        size++;
    }

    // Return pointer to element at index
    Node* getNodeAt(int index) const {
        if (index < 0 || index >= size) return nullptr;
        Node* cur = head;
        for (int i = 0; i < index; i++) {
            cur = cur->next;
        }
        return cur;
    }

    double getAt(int index) const {
        Node* node = getNodeAt(index);
        if (!node) {
            cerr << "Index out of range\n";
            return 0.0;
        }
        return node->value;
    }

    void setAt(int index, double v) {
        Node* node = getNodeAt(index);
        if (!node) {
            cerr << "Index out of range\n";
            return;
        }
        node->value = v;
    }

    void clear() {
        Node* cur = head;
        while (cur) {
            Node* nxt = cur->next;
            delete cur;
            cur = nxt;
        }
        head = tail = nullptr;
        size = 0;
    }
};

// Matrix stored as an array of lists
struct Matrix {
    int n;
    DoublyLinkedList* rows;

    Matrix(int n_ = 0) : n(n_), rows(nullptr) {
        if (n > 0) {
            rows = new DoublyLinkedList[n];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    rows[i].push_back(0.0);
        }
    }

    ~Matrix() {
        if (rows) {
            for (int i = 0; i < n; i++) rows[i].clear();
            delete[] rows;
        }
    }

    double get(int i, int j) const { return rows[i].getAt(j); }
    void set(int i, int j, double v) { rows[i].setAt(j, v); }

    void print(const string& name) const {
        cout << "Matrix " << name << ":\n";
        for (int i = 0; i < n; i++) {
            Node* cur = rows[i].head;
            while (cur) {
                cout << cur->value << " ";
                cur = cur->next;
            }
            cout << "\n";
        }
        cout << "\n";
    }
};

// Main: LU decomposition
int main() {
    const int n = 3;

    // Example matrix A
    double A_data[n][n] = {
        {2.0, -1.0,  1.0},
        {3.0,  3.0,  9.0},
        {3.0,  3.0,  5.0}
    };

    // Vector B
    double B[n] = {2.0, -1.0, 4.0};

    // Create matrices A, L, U
    Matrix A(n), L(n), U(n);

    // Initialize A, L, U
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A.set(i, j, A_data[i][j]);
            U.set(i, j, A_data[i][j]);
            L.set(i, j, (i == j) ? 1.0 : 0.0);
        }
    }

    // 1) LU Decomposition (Doolittle)
    for (int k = 0; k < n; k++) {
        double pivot = U.get(k, k);

        if (fabs(pivot) < 1e-9) {
            cout << "Zero pivot — decomposition failed.\n";
            return 0;
        }

        for (int i = k + 1; i < n; i++) {
            double factor = U.get(i, k) / pivot;
            L.set(i, k, factor);

            for (int j = k; j < n; j++) {
                double val = U.get(i, j) - factor * U.get(k, j);
                U.set(i, j, val);
            }
        }
    }

    // 2) Solve L * Y = B  (forward)
    double Y[n];
    for (int i = 0; i < n; i++) {
        Y[i] = B[i];
        for (int j = 0; j < i; j++) {
            Y[i] -= L.get(i, j) * Y[j];
        }
    }

    // 3) Solve U * X = Y 
    double X[n];
    for (int i = n - 1; i >= 0; i--) {
        X[i] = Y[i];
        for (int j = i + 1; j < n; j++) {
            X[i] -= U.get(i, j) * X[j];
        }

        double diag = U.get(i, i);
        if (fabs(diag) < 1e-9) {
            cout << "Zero diagonal in U — no unique solution.\n";
            return 0;
        }
        X[i] /= diag;
    }

    // Print results
    cout << "Solution X:\n";
    for (int i = 0; i < n; i++) cout << X[i] << " ";
    cout << "\n\n";

    L.print("L");
    U.print("U");

    return 0;
}