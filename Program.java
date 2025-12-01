package com.example.demo1;

import java.util.Scanner;

public class Program {

    static int N = 3; // розмірність системи

    // Обчислення F(X)
    static void FM(double[] X, double[] F) {
        F[0] = X[0] + Math.exp(X[0] - 1.0) + Math.pow(X[1] + X[2], 2) - 27.0;
        F[1] = X[0] * Math.exp(X[1] - 2.0) + X[2] * X[2] - 10.0;
        F[2] = X[2] + Math.sin(X[1] - 2.0) + X[1] * X[1] - 7.0;
    }

    // Матриця Якобі (чисельне диференціювання)
    static double[][] Jacob(double[] X) {
        double[][] J = new double[N][N];
        double[] F = new double[N];
        double[] Fp = new double[N];

        FM(X, F);

        double h = 1e-6;

        for (int j = 0; j < N; j++) {
            X[j] += h;
            FM(X, Fp);

            for (int i = 0; i < N; i++) {
                J[i][j] = (Fp[i] - F[i]) / h;
            }

            X[j] -= h;
        }
        return J;
    }

    // Метод Гауса
    static void GAUSS(double[][] A, double[] B, double[] X) {
        int n = N;

        double[][] M = new double[n][n];
        double[] Y = new double[n];

        for (int i = 0; i < n; i++) {
            System.arraycopy(A[i], 0, M[i], 0, n);
            Y[i] = B[i];
        }

        // Прямий хід
        for (int k = 0; k < n - 1; k++) {

            // Пошук максимального елемента
            int pivot = k;
            double max = Math.abs(M[k][k]);

            for (int i = k + 1; i < n; i++) {
                if (Math.abs(M[i][k]) > max) {
                    max = Math.abs(M[i][k]);
                    pivot = i;
                }
            }

            // Перестановка рядків
            if (pivot != k) {
                double[] tmp = M[k];
                M[k] = M[pivot];
                M[pivot] = tmp;

                double tmpB = Y[k];
                Y[k] = Y[pivot];
                Y[pivot] = tmpB;
            }

            for (int i = k + 1; i < n; i++) {
                double factor = M[i][k] / M[k][k];
                for (int j = k; j < n; j++) {
                    M[i][j] -= factor * M[k][j];
                }
                Y[i] -= factor * Y[k];
            }
        }

        // Зворотній хід
        for (int i = n - 1; i >= 0; i--) {
            double sum = 0;
            for (int j = i + 1; j < n; j++) {
                sum += M[i][j] * X[j];
            }
            X[i] = (Y[i] - sum) / M[i][i];
        }
    }

    // Метод Ньютона
    static void Newton(double[] X, double eps, int Kmax) {

        double[] F = new double[N];
        double[] Dx = new double[N];

        for (int k = 1; k <= Kmax; k++) {

            FM(X, F);
            double[][] J = Jacob(X);

            // Розв'язання J * Dx = F
            for (int i = 0; i < N; i++) Dx[i] = 0;

            GAUSS(J, F, Dx);

            // X = X - Dx
            double dxmax = 0;
            for (int i = 0; i < N; i++) {
                X[i] -= Dx[i];
                dxmax = Math.max(dxmax, Math.abs(Dx[i]));
            }

            if (dxmax < eps) {
                System.out.println("\nRoot found in " + k + " iterations:");
                for (int i = 0; i < N; i++)
                    System.out.printf("x[%d] = %.12f\n", i + 1, X[i]);
                return;
            }
        }

        System.out.println("Solution not found within Kmax iterations.");
    }

    // Головна функція
    public static void main(String[] args) {
        Scanner sc = new Scanner(System.in);

        double[] X0 = new double[N];

        System.out.println("Enter initial values X1, X2, X3:");
        for (int i = 0; i < N; i++)
            X0[i] = sc.nextDouble();

        System.out.print("Enter Eps: ");
        double eps = sc.nextDouble();

        System.out.print("Enter Kmax: ");
        int Kmax = sc.nextInt();

        Newton(X0, eps, Kmax);
    }
}
