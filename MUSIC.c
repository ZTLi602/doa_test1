/*
 * MUSIC 算法的 C 语言实现
 * 多信号分类 (Multiple Signal Classification) 算法用于 DOA 估计
 * 
 * 作者：学习项目
 * 日期：2026 年 3 月
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

// 定义常数
#define PI 3.14159265358979323846
#define T 6              // 阵元个数
#define M 5              // 信源个数
#define L 1000           // 快拍数
#define SNR 0            // 信噪比 (dB)
#define NUM_ANGLES 5     // 待估计角度个数
#define SCAN_RANGE 180   // 扫描范围 -90 到 90 度
#define SCAN_STEP 0.5    // 扫描步长

// 全局变量
double complex A[T][NUM_ANGLES];      // 方向矩阵
double complex S[NUM_ANGLES][L];      // 信源信号
double complex X[T][L];               // 接收信号
double complex Rxx[T][T];             // 协方差矩阵
double complex En[T][T-M];            // 噪声子空间
double Pmusic[SCAN_RANGE/SCAN_STEP + 1];  // 空间谱

// 真实角度
int theta[NUM_ANGLES] = {-60, -30, 0, 30, 60};

// 函数声明
void generate_signals(void);
void add_awgn_noise(double snr_db);
void compute_covariance_matrix(void);
void eigenshuffle(double complex matrix[T][T], double complex V[T][T], double D[T]);
void compute_noise_subspace(double complex V[T][T], double D[T]);
void compute_spectrum(void);
void save_results(const char* filename);
double sind(double x);
double randn(void);

/**
 * 主函数
 */
int main() {
    printf("===========================================\n");
    printf("       MUSIC 算法 DOA 估计 (C 语言实现)\n");
    printf("===========================================\n\n");
    
    printf("参数设置:\n");
    printf("  阵元个数 T = %d\n", T);
    printf("  信源个数 M = %d\n", M);
    printf("  快拍数 L = %d\n", L);
    printf("  信噪比 SNR = %d dB\n", SNR);
    printf("  真实角度：");
    for(int i = 0; i < NUM_ANGLES; i++) {
        printf("%d° ", theta[i]);
    }
    printf("\n\n");
    
    // 步骤 1: 构建方向矢量
    printf("步骤 1: 构建方向矢量矩阵...\n");
    int d[T];
    for(int i = 0; i < T; i++) {
        d[i] = i;
    }
    
    // 计算方向矩阵 A
    for(int i = 0; i < T; i++) {
        for(int j = 0; j < NUM_ANGLES; j++) {
            double phase = -PI * d[i] * sind(theta[j]);
            A[i][j] = ccos(phase) + I * csin(phase);  // exp(-j*pi*d'*sind(theta))
        }
    }
    printf("  方向矩阵构建完成\n\n");
    
    // 步骤 2: 生成信号并添加噪声
    printf("步骤 2: 生成信源信号并添加 AWGN 噪声...\n");
    generate_signals();
    add_awgn_noise(SNR);
    printf("  信号生成完成\n\n");
    
    // 步骤 3: 计算协方差矩阵
    printf("步骤 3: 计算协方差矩阵...\n");
    compute_covariance_matrix();
    printf("  协方差矩阵计算完成\n\n");
    
    // 步骤 4: 特征值分解
    printf("步骤 4: 特征值分解...\n");
    double complex V[T][T];
    double D[T];
    eigenshuffle(Rxx, V, D);
    printf("  特征值分解完成\n");
    printf("  特征值 (从大到小): ");
    for(int i = 0; i < T; i++) {
        printf("%.4f ", D[i]);
    }
    printf("\n\n");
    
    // 步骤 5: 提取噪声子空间
    printf("步骤 5: 提取噪声子空间...\n");
    compute_noise_subspace(V, D);
    printf("  噪声子空间提取完成\n\n");
    
    // 步骤 6: 计算空间谱
    printf("步骤 6: 计算 MUSIC 空间谱...\n");
    compute_spectrum();
    printf("  空间谱计算完成\n\n");
    
    // 保存结果到文件
    save_results("music_spectrum.txt");
    
    printf("===========================================\n");
    printf("计算完成！结果已保存到 music_spectrum.txt\n");
    printf("===========================================\n");
    
    return 0;
}

/**
 * 生成随机高斯信号
 */
void generate_signals(void) {
    // 生成信源信号 S (M×L 的复数矩阵)
    for(int m = 0; m < NUM_ANGLES; m++) {
        for(int l = 0; l < L; l++) {
            double real = randn() / sqrt(2.0);
            double imag = randn() / sqrt(2.0);
            S[m][l] = real + I * imag;
        }
    }
    
    // 计算接收信号 X = A * S
    for(int t = 0; t < T; t++) {
        for(int l = 0; l < L; l++) {
            X[t][l] = 0;
            for(int m = 0; m < NUM_ANGLES; m++) {
                X[t][l] += A[t][m] * S[m][l];
            }
        }
    }
}

/**
 * 添加加性白高斯噪声 (AWGN)
 */
void add_awgn_noise(double snr_db) {
    // 计算信号功率
    double signal_power = 0;
    for(int t = 0; t < T; t++) {
        for(int l = 0; l < L; l++) {
            signal_power += cabs(X[t][l]) * cabs(X[t][l]);
        }
    }
    signal_power /= (T * L);
    
    // 根据 SNR 计算噪声功率
    double snr_linear = pow(10, snr_db / 10.0);
    double noise_power = signal_power / snr_linear;
    double noise_std = sqrt(noise_power / 2.0);  // 实部和虚部的标准差
    
    // 添加噪声
    for(int t = 0; t < T; t++) {
        for(int l = 0; l < L; l++) {
            double noise_real = randn() * noise_std;
            double noise_imag = randn() * noise_std;
            X[t][l] += noise_real + I * noise_imag;
        }
    }
}

/**
 * 计算协方差矩阵 Rxx = X * X^H / L
 */
void compute_covariance_matrix(void) {
    for(int i = 0; i < T; i++) {
        for(int j = 0; j < T; j++) {
            Rxx[i][j] = 0;
            for(int l = 0; l < L; l++) {
                Rxx[i][j] += X[i][l] * conj(X[j][l]);  // X * X^H
            }
            Rxx[i][j] /= L;
        }
    }
}

/**
 * 特征值分解并排序 (简化版本，使用雅可比方法)
 * 注意：这是一个简化的实现，实际应用中应使用 LAPACK 等数值库
 */
void eigenshuffle(double complex matrix[T][T], double complex V[T][T], double D[T]) {
    // 初始化 V 为单位矩阵
    for(int i = 0; i < T; i++) {
        for(int j = 0; j < T; j++) {
            V[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
    
    // 复制矩阵到临时变量
    double complex temp[T][T];
    for(int i = 0; i < T; i++) {
        for(int j = 0; j < T; j++) {
            temp[i][j] = matrix[i][j];
        }
    }
    
    // 雅可比迭代法求特征值和特征向量 (简化版)
    int max_iter = 100;
    double tolerance = 1e-10;
    
    for(int iter = 0; iter < max_iter; iter++) {
        // 找到最大的非对角元素
        double max_val = 0;
        int p = 0, q = 1;
        
        for(int i = 0; i < T; i++) {
            for(int j = i+1; j < T; j++) {
                double val = cabs(temp[i][j]);
                if(val > max_val) {
                    max_val = val;
                    p = i;
                    q = j;
                }
            }
        }
        
        // 如果最大非对角元素足够小，则收敛
        if(max_val < tolerance) break;
        
        // 计算旋转角
        double complex app = temp[p][p];
        double complex aqq = temp[q][q];
        double complex apq = temp[p][q];
        
        double phi = 0.5 * catan2(2.0 * creal(apq), creal(app) - creal(aqq));
        double c = cos(phi);
        double s = sin(phi);
        
        // 雅可比旋转
        for(int i = 0; i < T; i++) {
            if(i != p && i != q) {
                double complex aip = temp[i][p];
                double complex aiq = temp[i][q];
                temp[i][p] = c * aip - s * aiq;
                temp[i][q] = s * aip + c * aiq;
                temp[p][i] = conj(temp[i][p]);
                temp[q][i] = conj(temp[i][q]);
            }
        }
        
        double complex new_app = c*c*creal(app) + s*s*creal(aqq) - 2*s*c*creal(apq);
        double complex new_aqq = s*s*creal(app) + c*c*creal(aqq) + 2*s*c*creal(apq);
        temp[p][p] = new_app;
        temp[q][q] = new_aqq;
        temp[p][q] = 0;
        temp[q][p] = 0;
        
        // 更新特征向量
        for(int i = 0; i < T; i++) {
            double complex vip = V[i][p];
            double complex viq = V[i][q];
            V[i][p] = c * vip - s * viq;
            V[i][q] = s * vip + c * viq;
        }
    }
    
    // 提取特征值 (对角线元素的实部)
    for(int i = 0; i < T; i++) {
        D[i] = creal(temp[i][i]);
    }
    
    // 按特征值从大到小排序
    for(int i = 0; i < T-1; i++) {
        for(int j = i+1; j < T; j++) {
            if(D[j] > D[i]) {
                // 交换特征值
                double temp_d = D[i];
                D[i] = D[j];
                D[j] = temp_d;
                
                // 交换特征向量
                for(int k = 0; k < T; k++) {
                    double complex temp_v = V[k][i];
                    V[k][i] = V[k][j];
                    V[k][j] = temp_v;
                }
            }
        }
    }
}

/**
 * 提取噪声子空间 (对应最小特征值的特征向量)
 */
void compute_noise_subspace(double complex V[T][T], double D[T]) {
    // 噪声子空间由第 M+1 到第 T 个特征向量组成
    for(int i = 0; i < T; i++) {
        for(int j = M; j < T; j++) {
            En[i][j-M] = V[i][j];
        }
    }
}

/**
 * 计算 MUSIC 空间谱
 */
void compute_spectrum(void) {
    int d[T];
    for(int i = 0; i < T; i++) {
        d[i] = i;
    }
    
    int num_points = 0;
    
    // 遍历每个角度 (-90 到 90 度)
    for(double angle = -90.0; angle <= 90.0; angle += SCAN_STEP) {
        // 计算导向矢量 a
        double complex a[T];
        for(int i = 0; i < T; i++) {
            double phase = -PI * d[i] * sind(angle);
            a[i] = ccos(phase) + I * csin(phase);
        }
        
        // 计算 Pmusic = 1 / (a^H * En * En^H * a)
        // 先计算 En^H * a
        double complex EnHa[T-M];
        for(int j = 0; j < T-M; j++) {
            EnHa[j] = 0;
            for(int i = 0; i < T; i++) {
                EnHa[j] += conj(En[i][j]) * a[i];
            }
        }
        
        // 计算 a^H * En * En^H * a = |En^H * a|^2
        double denominator = 0;
        for(int j = 0; j < T-M; j++) {
            denominator += cabs(EnHa[j]) * cabs(EnHa[j]);
        }
        
        // 避免除零
        if(denominator < 1e-10) {
            denominator = 1e-10;
        }
        
        // 计算谱值
        Pmusic[num_points] = 1.0 / denominator;
        num_points++;
    }
    
    // 归一化
    double max_val = 0;
    for(int i = 0; i < num_points; i++) {
        if(Pmusic[i] > max_val) {
            max_val = Pmusic[i];
        }
    }
    
    for(int i = 0; i < num_points; i++) {
        Pmusic[i] /= max_val;
    }
    
    // 转换为 dB
    for(int i = 0; i < num_points; i++) {
        Pmusic[i] = 10.0 * log10(Pmusic[i]);
    }
}

/**
 * 保存结果到文件
 */
void save_results(const char* filename) {
    FILE* fp = fopen(filename, "w");
    if(fp == NULL) {
        printf("错误：无法打开文件 %s\n", filename);
        return;
    }
    
    fprintf(fp, "# MUSIC 算法空间谱数据\n");
    fprintf(fp, "# 角度 (度)    谱值 (dB)\n");
    fprintf(fp, "#========================\n");
    
    int num_points = SCAN_RANGE / SCAN_STEP + 1;
    for(int i = 0; i < num_points; i++) {
        double angle = -90.0 + i * SCAN_STEP;
        fprintf(fp, "%8.2f    %12.6f\n", angle, Pmusic[i]);
    }
    
    fclose(fp);
}

/**
 * 角度转弧度 (sin 函数，输入为角度)
 */
double sind(double x) {
    return sin(x * PI / 180.0);
}

/**
 * 生成标准正态分布随机数 (Box-Muller 变换)
 */
double randn(void) {
    static int has_spare = 0;
    static double spare;
    
    if(has_spare) {
        has_spare = 0;
        return spare;
    }
    
    double u, v, s;
    do {
        u = (rand() / (double)RAND_MAX) * 2.0 - 1.0;
        v = (rand() / (double)RAND_MAX) * 2.0 - 1.0;
        s = u * u + v * v;
    } while(s >= 1.0 || s == 0.0);
    
    s = sqrt(-2.0 * log(s) / s);
    spare = v * s;
    has_spare = 1;
    return u * s;
}
