#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <algorithm>

int main(){
    const double pi = 3.14159265358979323846;
    const double c = 1.0;   //流れの速さ
    const int N = 100;  //格子点の数
    const double nu = 0.5;  //クーラン数　ν = cΔt/Δx(1以下で安定)
    const double t_end = 1.0;

    const double dx = 1.0 / N;
    const double dt = nu * dx / c;
    const int nsteps = static_cast<int>(std::round(t_end / dt));

    //初期条件 
    std::vector<double> T(N), Tnew(N);
    for(int i = 0; i < N; i ++){
        double x = i * dx;
        if(x >= 0.25 && x < 0.5) T[i] = 1.0;
        else T[i] = 0.0;
    }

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

    //結果の出力と誤差の計算
    const double t = dt * nsteps;
    std::ofstream ofs("advec_lw_squ_result.csv");
    ofs << "x,T_num,T_exact\n";
    double max_err = 0.0;
    for (int i = 0; i < N; i ++){
        double x = i * dx;
        double xs = x - c * t; //水が最初にいた場所を求める
        xs = xs - std::floor(xs); //その場所を0~1の範囲に戻す
        double exact;
        if(xs >= 0.25 && xs < 0.5) exact = 1.0;
        else exact = 0.0;
        max_err = std::max(max_err, std::abs(T[i] - exact));
        ofs << x << "," << T[i] << "," << exact << "\n";
    }

    std::cout << "N = " << N << ", dt = " << dt << ", steps = " << nsteps
    << ", t = " << t << "\n";
    std::cout << "最大誤差 = " << max_err << "\n";
    return 0;
}