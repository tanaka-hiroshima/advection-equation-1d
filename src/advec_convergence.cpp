#include <cmath>
#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>

//風上差分で解いて、最大誤差を返す関数
//初期条件は sin(2πx)、t_end = 1.0
double solve_upwind(int N, double nu){
    const double pi = 3.14159265358979323846;
    const double c = 1.0;   //流れの速さ
    const double t_end = 1.0;
    const double dx = 1.0 / N;
    const double dt = nu * dx / c;
    const int nsteps = static_cast<int>(std::round(t_end / dt));

    //初期条件
    std::vector<double> T(N), Tnew(N);
    for (int i = 0; i < N; i ++) T[i] = std::sin(2 * pi * i * dx);

    //更新式
    for (int n = 0; n < nsteps; n ++){
        for (int i = 0; i < N; i ++){
            int left; //左隣の点
            if(i == 0) left = N - 1;
            else left = i - 1;
            Tnew[i] = T[i] - nu * (T[i] - T[left]);
        }
        T = Tnew;
    }

    //誤差の計算
    const double t = dt * nsteps;
    double max_err = 0.0;
    for (int i = 0; i < N; i ++){
        double x = i * dx;
        double exact = std::sin(2 * pi * (x - c * t));
        max_err = std::max(max_err, std::abs(T[i] - exact));
    }
    return max_err;
}

// Lax-Wendroff法で解いて、最大誤差を返す関数
double solve_lw(int N, double nu){
    const double pi = 3.14159265358979323846;
    const double c = 1.0;   //流れの速さ
    const double t_end = 1.0;
    const double dx = 1.0 / N;
    const double dt = nu * dx / c;
    const int nsteps = static_cast<int>(std::round(t_end / dt));

    //初期条件
    std::vector<double> T(N), Tnew(N);
    for (int i = 0; i < N; i ++) T[i] = std::sin(2 * pi * i * dx);

    //更新式
        //更新式
    for (int n = 0; n < nsteps; n ++){
        for (int i = 0; i < N; i ++){
            int left;   //左隣の点
            int right;  //右隣の点
            if(i == 0) left = N - 1;
            else left = i - 1;
            if(i == N - 1) right = 0;
            else right = i + 1;
            Tnew[i] = T[i] - (nu / 2) * (T[right] - T[left])
             + (nu * nu / 2) * (T[right] - 2 * T[i] + T[left]);
        }
        T = Tnew;
    }

    //誤差の計算
    const double t = dt * nsteps;
    double max_err = 0.0;
    for (int i = 0; i < N; i ++){
        double x = i * dx;
        double exact = std::sin(2 * pi * (x - c * t));
        max_err = std::max(max_err, std::abs(T[i] - exact));
    }
    return max_err;
}

int main() {
    std::vector<int> Ns = {25, 50, 100, 200, 400};
    std::ofstream ofs("convergence_advec.csv");
    ofs << "N,dx,err_upwind,err_lw\n";
    double err_upwind = 0.0;
    double err_lw = 0.0;
    for (int N : Ns){
        const double dx = 1.0 / N;
        err_upwind = solve_upwind(N, 0.5);
        err_lw = solve_lw(N, 0.5);
        ofs << N << "," << dx << "," << err_upwind << "," << err_lw << "\n";
    }
    return 0;
}