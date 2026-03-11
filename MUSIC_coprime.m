clear; 
close all;

%% === 1. 参数设置与信号生成 ===
% 互质阵列参数
d = [0 2 3 4 6 9];   % 物理阵元位置
T = length(d);       

M = 4;               % 信源个数 (尝试增加到6个也能分辨，因为自由度增加了)
theta = [-60 -45 -20 20]; 
SNR = 10;             % 信噪比 (SS-MUSIC抗噪性能通常较好，可适当降低)
L = 1000;            % 快拍数

% 构造接收信号
A = exp(-1i*pi*d'*sind(theta)); 
S = (randn(M,L) + 1j*randn(M,L))/sqrt(2); 
x = A*S;
X = awgn(x, SNR, 'measured');

% 计算物理阵列协方差矩阵
Rxx = X*X'/L;

%% === 2. 构建差分共阵与虚拟信号 (核心部分) ===

% 2.1 向量化协方差矩阵
z = Rxx(:); % z 是 T^2 x 1 的向量

% 2.2 计算所有阵元的差值 (Diff Lags)
% D_matrix(i,j) = d(i) - d(j)
[J_mat, I_mat] = meshgrid(d, d); 
Diff_lags = I_mat - J_mat;
diff_vec = Diff_lags(:); % 对应 z 的每一项的滞后值

% 2.3 冗余平均 (Difference Mean)
% 找出所有唯一的滞后值
unique_lags = unique(diff_vec); 
z_avg = zeros(size(unique_lags));

% 对每个唯一的滞后值，找出 z 中对应的所有元素并求平均
for k = 1:length(unique_lags)
    lag = unique_lags(k);
    idx = find(diff_vec == lag);
    z_avg(k) = mean(z(idx));
end

%% === 3. 提取最大连续虚拟 ULA ===
% 互质阵列通常中间是连续的，两头有空洞
% 我们需要从 lag=0 开始向两边寻找最大的连续范围 [-Lc, Lc]

Lc = 0;
while ismember(Lc + 1, unique_lags)
    Lc = Lc + 1;
end
fprintf('探测到的最大连续虚拟 ULA 范围: [-%d, %d]\n', Lc, Lc);


% 提取连续部分的虚拟信号向量 r_vec
% 我们需要从 -Lc 到 Lc 的数据，但在构造Toeplitz矩阵时，
% 通常只需要 r(0) 到 r(Lc) 这一半构建 Hermitian 矩阵
virtual_ula_indices = 0:Lc; 
r_virtual = zeros(Lc+1, 1);

for k = 1:length(virtual_ula_indices)
    lag_val = virtual_ula_indices(k);
    % 在 z_avg 中找到对应 lag 的值
    r_virtual(k) = z_avg(unique_lags == lag_val);
end

%% === 4. 空间平滑 (Spatial Smoothing) ===

R_ss = toeplitz(conj(r_virtual), r_virtual'); 
% R_ss 的维度是 (Lc+1) x (Lc+1)，此处为 8x8
% 理论上最大可估计信源数为 Lc = 7

%% === 5. SS-MUSIC 谱估计 ===

% 特征分解
[V, D] = eigenshuffle(R_ss);

En = V(:, M+1:end); 

% 空间谱扫描
angle_scan = -90:0.1:90;
P_ss = zeros(size(angle_scan));

% 虚拟 ULA 的导向矢量 (阵元间距为标准半波长，位置是 0:Lc)
d_virtual = (0:Lc)'; 

for i = 1:length(angle_scan)
    a_v = exp(-1i*pi*d_virtual*sind(angle_scan(i)));
    P_ss(i) = 1 / (a_v' * (En*En') * a_v);
end

P_ss = abs(P_ss);
P_ss = 10*log10(P_ss / max(P_ss));

%% === 6. 绘图 ===
figure;
plot(angle_scan, P_ss, 'r-', 'LineWidth', 2);
hold on;
% 标出真实角度
for k=1:M
    xline(theta(k), '--k');
end
xlabel('入射角 (degree)');
ylabel('空间谱 (dB)');
title(['SS-MUSIC (虚拟连续ULA范围: -', num2str(Lc), ' to ', num2str(Lc), ')']);
legend('SS-MUSIC 谱', '真实角度');
grid on;
xlim([-90 90]);