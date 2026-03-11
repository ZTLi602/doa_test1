clear all;
clc;
close all;

%% 参数设定
lenda = 1;                                           % 波长
d = lenda/2;                                         % 阵元间距，可设 2*d = lambda
theta = [-30 0 45 60];                          % 待估计角度
idx = 0:1:7;                              % 阵元位置索引
N = length(idx);                                      % 阵元数=8
K = length(theta);                                    % 信源数
L = 512;                                              % 快拍数
SNR = 10;                                             % 信噪比
%% 信号模型建立
S = randn(K, L) + 1j*randn(K,L);                      % 复信号矩阵S，维度为K*T
A = exp(-1j*pi*idx'*sind(theta));                       % 2d = lambda，直接忽略不写
X1 = A*S;                                              % 接收矩阵X，维度为M*T
X = awgn(X1,SNR,'measured');                           % 添加噪声

%% ESPRIT 算法
% 计算协方差矩阵
R = X*X'/L;
% 特征值分解并取得信号子空间
% [V,D] = eig(R);                                       % 特征值分解
% [D,I] = sort(diag(D),'descend');
% V = V(:, I);                                  % 对应特征矢量排序，fliplr 之后，较大特征值对应的特征矢量在前面
% Us = V(:, 1:K);                                       % 信号子空间
[U,S,V]=svd(R);
Us=U(:,1:K);
% 角度估计
Ux = Us(1:N-1, :);                                    %分别取出前N-1行和后N-1行
Uy = Us(2:N, :);
Psi=Uy\Ux;
[L,Phi] = eig(Psi);                                   %对Psi求特征值
Theta = asind(angle(diag(Phi))/pi);             % 估计角度
Theta = sort(Theta);

p=ones(1,K);

%% 绘制功率谱图
figure;
stem(Theta,p);
xlabel('角度');
ylabel('功率谱 (dB)');
xlim([-90 90]);
grid on;
disp('估计结果：');
disp(Theta);
