% ss_music.m
clear;
clc;
close all;

%% 参数设定
d = 0.5;                                         % 阵元间距，可设 2*d = lambda
theta = [-30,-10,30,60];                        % 待估计角度
idx = 1:1:8; idx = idx';                              % 阵元位置索引    是处理过后去冗余的那个阵列
M = length(idx);                                      % 阵元数
s = length(theta);                                    % 信源数
T = 512;                                              % 快拍数
SNR = 10;                                             % 信噪比

%% 信号模型建立
coef = randn(s,1) + 1j*randn(s,1);
sig = randn(1,T) + 1j*randn(1,T);                     % 构造K个相干的信号
S = coef*sig;                                         % 复信号矩阵S，维度为K*T
A = exp(-1j*pi*idx*sind(theta));                      
X = A*S;                                              % 接收矩阵X，维度为M*T
X = awgn(X,SNR,'measured');                           % 添加噪声

%% SS-MUSIC 算法
% 计算协方差矩阵
R = X*X'/T;

% 重构协方差矩阵使得秩恢复，注意P和L均需要大于或等于K
P = M-3;                                              % 单个子阵列中的阵元数，自行设置
L = M-P+1;                                            % 子阵列数目
% 方法一，前向空间平滑 FSS
Rf = zeros(P, P);
for i = 1:L
    Rf = Rf + R(i:i+P-1, i:i+P-1);
end

% 方法二，后向空间平滑 BSS
Rb = zeros(P, P);
J = fliplr(eye(M));                                   % 翻转对角阵
Rj = J*(conj(R))*J;
for i = 1:L
    Rb = Rb + Rj(i:i+P-1, i:i+P-1);
end

% 方法三，前后向空间平滑 FBSS
Rfb = zeros(P, P);
Rjj = (R+Rj)/2;                                       % 利用前面求的Rj
for i = 1:L
    Rfb = Rfb + Rjj(i:i+P-1, i:i+P-1);
end

% 重新构造协方差之后需要重新设定一些参数，如果想查看传统MUSIC算法对相干信号模型的结果，只需注释下面三行即可
R = Rf/L;                                            % 该行用作选取具体的重构方法，假若选用方法一，则R = Rf/L
M = P;                                                % 此时需要设置构造后的阵元数为P
idx = 1:1:M; idx = idx';                              % 并且设置构造后的索引

% 特征值分解并取得噪声子空间
[U,D] = eigenshuffle(R);                                       % 特征值分解
Un = U(:, s+1:M);                                     % 噪声子空间
Gn = Un*Un';
% 空间谱搜索
searchGrids = 0.1;                                    % 搜索间隔
ang = (-90:searchGrids:90);
Pmusic = zeros(1, length(ang));                       % 空间谱
for i = 1:length(ang)
    a = exp(-1j*pi*idx*sind(ang(i)));
    Pmusic(:, i) = 1/(a'*Gn*a);
end
% 归一化处理，单位化为 db
Pmusic = abs(Pmusic);
Pmusic = 10*log10(Pmusic/max(Pmusic));
% 作图
figure;
plot(ang, Pmusic, '-', 'LineWidth', 1.5);
set(gca, 'XTick',(-90:30:90));
xlabel('\theta(\circ)', 'FontSize', 12);
ylabel('空间谱(dB)', 'FontSize', 12);
% 找出空间谱Pmusic中的峰值并得到其对应角度
[pks, locs] = findpeaks(Pmusic);                      % 找极大值
[pks, id] = sort(pks);
locs = locs(id(end-s+1:end))-1;
Theta = locs*searchGrids - 90;
Theta = sort(Theta);
disp('估计结果：');
disp(Theta);
