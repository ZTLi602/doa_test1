clear all
close all

M = 33;               % 行方向的物理阵元数  17*33
N = 17;               % 列方向的物理阵元数
dx_row = -(M-1)/2:(M-1)/2;     % 行方向阵元位置
dx_col = -(N-1)/2:(N-1)/2;     % 列方向阵元位置
% [X,Y]=meshgrid(dx_row,dx_col);
% figure('Position', [100 100 800 400])
% hold on
% grid on
% % 绘制原始阵列（蓝色）
% plot(X(:), Y(:), 'ro',...
%     'MarkerSize',5,...
%     'MarkerFaceColor', [0.8 0.2 0.2],...
%     'LineWidth',1.2)
% hold off
K = 3;                % DOA信号源数量
theta = [10 20 30];   % 方位角 (degrees)
phi = [15 25 20];     % 俯仰角 (degrees)
snr = 10;             % 输入信噪比 (dB)
L = 500;              % 快拍数

% 构造方向矩阵 A0 和 A1
A0 = exp(1j * pi * dx_row.' * (sind(theta) .* cosd(phi)));   %行方向    
A1 = exp(1j * pi * dx_col.' * (sind(theta) .* sind(phi)));   %列方向
% Khatri-Rao 积生成接收信号模型
S = randn(K, L);
% X0 = khatriRao(A1, A0);         %合并，***如果重复就会有冗余  ？？
% 添加噪声
X0=[];
for im=1:N
    xxx=diag(A1(im,:));  
    X0=[X0;A0*diag(A1(im,:))*S];
end
X = awgn(X0, snr, 'measured');          % 561*200 (17*33=561)

% 如果矩形区域点不连续，就要取出其中的最大连续部分。
% 对于X来说，需要进行去重取连续操作，确保最终获得的X是无冗余且连续的

% 构造酉矩阵 Q
J1_row = eye(M-1, M);      % 前 M-1 列
J2_row = rot90(J1_row, 2); % 后 M-1 列
Q_row = qq(M);             % 酉矩阵 M*M
J1_col = eye(N-1, N);      % 前 N-1 列
J2_col = rot90(J1_col, 2); % 后 N-1 列
Q_col = qq(N);             % 酉矩阵 N*N

% 转化为实值接收信号
Y = kron(Q_col', Q_row') * X;        % 实值接收信号

% 构造 K1 和 K2 矩阵
Q0_row = qq(M-1);         % 酉矩阵 (M-1)*(M-1)
K1_row = real(Q0_row' * J2_row * Q_row);
K2_row = imag(Q0_row' * J2_row * Q_row);
Q0_col = qq(N-1);         % 酉矩阵 (N-1)*(N-1)
K1_col = real(Q0_col' * J2_col * Q_col);
K2_col = imag(Q0_col' * J2_col * Q_col);

I_row = eye(M);
I_col = eye(N);
Ku1 = kron(I_col, K1_row);
Ku2 = kron(I_col, K2_row);
Kv1 = kron(K1_col, I_row);
Kv2 = kron(K2_col, I_row);

% 实值协方差矩阵
E = [real(Y), imag(Y)];
Ey = Y * Y' / L;          % 实值协方差矩阵 561*561
[V, D] = eig(Ey);
EVAs = diag(D).';
[EVAs, I0] = sort(EVAs);
EVAs = fliplr(EVAs);
EVs = fliplr(V(:, I0));
Es = EVs(:, 1:K);         % 信号子空间 561*K

% 计算 fiu 和 fiv
fiu = pinv(Ku1 * Es) * Ku2 * Es;
fiv = pinv(Kv1 * Es) * Kv2 * Es;

% 合并并求解特征值
F = fiu + 1j * fiv;
[VV, DD] = eig(F);
EVA = diag(DD).';
u = 2 * atan(real(EVA)) / pi;       % sind(theta) * cosd(phi)
v = 2 * atan(imag(EVA)) / pi;       % sind(theta) * sind(phi)

% 估计方位角和俯仰角
theta_es = asind(sqrt(u.^2 + v.^2));
phi_es = atand(v ./ u);

disp('Estimated theta:');
disp(theta_es);
disp('Estimated phi:');
disp(phi_es);