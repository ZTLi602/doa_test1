clc
clear
close all

% =========================================================================
% 1. 参数设置 (Parameter Setup)
% =========================================================================
M = 2; N = 3;
% 定义平行互质阵列的传感器位置
p_idx = unique([0:N:N*(2*M-1), 0:M:M*(N-1)]); 
Nt = length(p_idx); % 每个子阵的阵元数

% 目标设置 DoA (Direction of Arrival)
K = 2;
theta_true = [30, 60];  % 俯仰角 (Elevation)
phi_true   = [20, 40];  % 方位角 (Azimuth)

% =========================================================================
% 仿真循环设置 (Simulation Loop Setup)
% =========================================================================
SNR_values = -10:5:20; % 信噪比范围
MC_runs = 20;         % 蒙特卡洛次数
L = 1000;              % 快拍数 (Snapshots)

% 存储结果
avg_rmse_angle_sst = zeros(1, length(SNR_values));
avg_successrate_sst = zeros(1, length(SNR_values));

% 成功检测阈值
angle_thresh = 2; % 角度误差阈值 (度)

for snr_idx = 1:length(SNR_values)
    current_SNR = SNR_values(snr_idx);
    fprintf(' SNR = %d dB (%.1f%% complete)\n', current_SNR, (snr_idx-1)/length(SNR_values)*100);
    
    mc_rmse_angle = zeros(1, MC_runs);
    mc_success_rate = zeros(1, MC_runs);
    
    % =================================================================
    % 搜索网格设置 (Search Grid) - 粗精两级
    % =================================================================
    angle_step_coarse = 1.0; % 粗搜索步进
    angle_step_fine = 0.05;  % 精搜索步进
    angle_window = 2.0;      % 精搜索窗口
    
    if current_SNR > 10
        angle_step_fine = 0.02;
    end

    theta_search_coarse = min(theta_true)-10: angle_step_coarse :max(theta_true)+10;
    phi_search_coarse   = min(phi_true)-10: angle_step_coarse :max(phi_true)+10;

    for mc_run = 1:MC_runs
        % =================================================================
        % 2. 信号生成 (Signal Generation) - 窄带模型
        % =================================================================
        % 信号源
        s = (randn(K, L) + 1j*randn(K, L)) / sqrt(2);
        
        % 定义物理阵列坐标 (12个传感器 x 2列)
        % 列1: x=0, y=p_idx; 列2: x=1, y=p_idx
        phys_y = [p_idx, p_idx].'; 
        phys_x = [zeros(1, length(p_idx)), ones(1, length(p_idx))].';
        
        % 构建流形矩阵 A (2*Nt x K)
        % 导向矢量: exp(-j*pi * (x*u + y*v)), 其中 u=sin(th)cos(ph), v=sin(th)sin(ph)
        A = zeros(2*Nt, K);
        for k = 1:K
            u = sind(theta_true(k)) * cosd(phi_true(k));
            v = sind(theta_true(k)) * sind(phi_true(k));
            % 注意：这里假设阵元间距为半波长 (d=0.5*lambda), 相位因子为 pi
            A(:, k) = exp(-1j * pi * (phys_x * u + phys_y * v));
        end
        
        % 接收信号
        x_clean = A * s;
        x = awgn(x_clean, current_SNR, 'measured');
        
        % 计算采样协方差矩阵
        Rx = (x * x') / L;
        
        % =================================================================
        % 3. 虚拟差分协阵列构建 (Difference Coarray Construction)
        % =================================================================
        % 计算最大滞后
        max_x_lag = max(phys_x) - min(phys_x); % 通常为 1
        max_y_lag = max(phys_y) - min(phys_y);
        
        coarray_x_dim = 2 * max_x_lag + 1;
        coarray_y_dim = 2 * max_y_lag + 1;
        
        x_lag_offset = max_x_lag + 1; 
        y_lag_offset = max_y_lag + 1;
        
        % 初始化差分阵列统计矩阵
        V_sum = zeros(coarray_x_dim, coarray_y_dim);
        C_count = zeros(coarray_x_dim, coarray_y_dim);
        
        % 遍历物理阵列的所有传感器对，进行冗余平均
        for i = 1:2*Nt
            for j = 1:2*Nt
                % 计算空间滞后
                x_lag = phys_x(i) - phys_x(j);
                y_lag = phys_y(i) - phys_y(j);
                
                % 转换为矩阵索引
                x_idx = x_lag + x_lag_offset;
                y_idx = y_lag + y_lag_offset;
                
                % 累加 Covariance 值
                V_sum(x_idx, y_idx) = V_sum(x_idx, y_idx) + Rx(i, j);
                C_count(x_idx, y_idx) = C_count(x_idx, y_idx) + 1;
            end
        end
        
        % 计算平均值得到虚拟阵列信号
        V_coarray = zeros(coarray_x_dim, coarray_y_dim);
        mask = C_count > 0;
        V_coarray(mask) = V_sum(mask) ./ C_count(mask);
        
        % =================================================================
        % 4. 2D 空间平滑 (2D Spatial Smoothing)
        % =================================================================
        % 提取连续部分 (Continuous Segment)
        % 对于互质阵列，我们需要找到 y 方向最长的连续段
        % X 方向通常只有 -1, 0, 1 (因为是两条线)
        
        % 这里沿用原逻辑，或动态寻找连续段
        % 简单起见，根据 M=2, N=3，连续范围大约在 -7 到 7 之间
        % 原代码使用了 V_3D_cont=V_coarray_3D(:,3:17,:); 对应 y 索引 3 到 17
        % 对应的 lag 是 -7 到 7 (长度15)
        
        % 检查索引边界防止越界
        y_center = y_lag_offset;
        y_radius = 7; % 互质特性 M=2, N=3 -> M*N + ...
        y_start = y_center - y_radius;
        y_end = y_center + y_radius;
        
        if y_start < 1 || y_end > coarray_y_dim
             error('Coarray continuous segment out of bounds');
        end
        
        % 提取连续段 [3 x 15]
        V_cont = V_coarray(:, y_start:y_end); 
        [N_x_cont, N_y_cont] = size(V_cont); 
        
        % 定义平滑子阵列尺寸 (Window Size)
        % 使得生成的矩阵满秩，通常取 (Len+1)/2
        M_x = (N_x_cont + 1) / 2; % 例如 (3+1)/2 = 2
        M_y = (N_y_cont + 1) / 2; % 例如 (15+1)/2 = 8
        
        num_sub_x = N_x_cont - M_x + 1;
        num_sub_y = N_y_cont - M_y + 1;
        num_sub_total = num_sub_x * num_sub_y;
        
        % 构建平滑后的协方差矩阵 Rss
        vec_len = M_x * M_y;
        Rss_final = zeros(vec_len, vec_len);
        
        for xi = 1:num_sub_x
            for yi = 1:num_sub_y
                % 提取子块
                V_sub = V_cont(xi : xi+M_x-1, yi : yi+M_y-1);
                % 向量化 (注意 reshape 顺序要与导向矢量构建一致)
                % 这里我们先变 Y 再变 X，对应 kron(ax, ay)
                v_vec = reshape(V_sub.', [], 1); % 这里的转置是为了让 y 维度变化最快
                Rss_final = Rss_final + (v_vec * v_vec');
            end
        end
        Rss_final = sqrtm(Rss_final / num_sub_total);
        
        % =================================================================
        % 5. 2D-MUSIC 谱估计
        % =================================================================
        % 特征分解
        [V_eig, D_eig] = eigenshuffle(Rss_final);
        Un = V_eig(:, K+1:end); % 噪声子空间
        
        % --- 5.1 粗搜索 (Coarse Search) ---
        Pmusic_coarse = zeros(length(theta_search_coarse), length(phi_search_coarse));
        
        for i = 1:length(theta_search_coarse)
            th = theta_search_coarse(i);
            for j = 1:length(phi_search_coarse)
                ph = phi_search_coarse(j);
                
                u = sind(th) * cosd(ph);
                v = sind(th) * sind(ph);
                
                % 构建平滑子阵的导向矢量 (维度 M_x * M_y)
                % 这里的坐标是基于平滑窗口的相对坐标
                % y 轴: 0 到 M_y-1
                % x 轴: 0 到 M_x-1
                % 顺序必须与 Rss_final 构建时的 reshape 顺序一致 (先y后x)
                
                ap_y = exp(-1j * pi * (0:M_y-1)' * v);
                ap_x = exp(-1j * pi * (0:M_x-1)' * u);
                a_vec = kron(ap_x, ap_y); % Kronecker 积: X 慢变, Y 快变
                
                Pmusic_coarse(i, j) = 1 / abs(a_vec' * (Un * Un') * a_vec);
            end
        end
        %  谱峰搜索
            [rows, cols] = size(Pmusic_coarse);
            is_peak = false(rows, cols);
            
            % 排除边界
            if rows > 2 && cols > 2
                center = Pmusic_coarse(2:end-1, 2:end-1);
                is_peak(2:end-1, 2:end-1) = ...
                    (center > Pmusic_coarse(1:end-2, 2:end-1)) & ...
                    (center > Pmusic_coarse(3:end,   2:end-1)) & ...
                    (center > Pmusic_coarse(2:end-1, 1:end-2)) & ...
                    (center > Pmusic_coarse(2:end-1, 3:end));
            end
            
            idx = find(is_peak);
            val = Pmusic_coarse(idx);
            [~, sort_i] = sort(val, 'descend');
            
            n = min(length(val), K);
            top_idx = idx(sort_i(1:n));
            
            [r, c] = ind2sub(size(Pmusic_coarse), top_idx);
            locs = [r, c];
            % peaks = Pmusic_coarse(top_idx);


        if isempty(locs)
             estimated_theta_coarse = theta_search_coarse(1); 
             estimated_phi_coarse = phi_search_coarse(1);
             num_found = 0;
        else
            row_idx = locs(:,1);
            col_idx = locs(:,2);
            estimated_theta_coarse = theta_search_coarse(row_idx);
            estimated_phi_coarse = phi_search_coarse(col_idx);
            num_found = length(row_idx);
        end
        
        % --- 5.3 精搜索 (Fine Search) ---
        estimated_theta = zeros(1, num_found);
        estimated_phi = zeros(1, num_found);
        
        for k_tgt = 1:num_found
            th_c = estimated_theta_coarse(k_tgt);
            ph_c = estimated_phi_coarse(k_tgt);
            
            th_fine_grid = (th_c - angle_window): angle_step_fine :(th_c + angle_window);
            ph_fine_grid = (ph_c - angle_window): angle_step_fine :(ph_c + angle_window);
            
            P_fine = zeros(length(th_fine_grid), length(ph_fine_grid));
            
            for ii = 1:length(th_fine_grid)
                th = th_fine_grid(ii);
                for jj = 1:length(ph_fine_grid)
                    ph = ph_fine_grid(jj);
                    u = sind(th) * cosd(ph);
                    v = sind(th) * sind(ph);
                    
                    ap_y = exp(-1j * pi * (0:M_y-1)' * v);
                    ap_x = exp(-1j * pi * (0:M_x-1)' * u);
                    a_vec = kron(ap_x, ap_y);
                    
                    P_fine(ii, jj) = 1 / abs(a_vec' * (Un * Un') * a_vec);
                end
            end
            
            [~, max_lin_idx] = max(P_fine(:));
            [r_f, c_f] = ind2sub(size(P_fine), max_lin_idx);
            estimated_theta(k_tgt) = th_fine_grid(r_f);
            estimated_phi(k_tgt)   = ph_fine_grid(c_f);
        end
        
        % =================================================================
        % 6. 误差计算 (RMSE Calculation)
        % =================================================================
        if num_found ~= K
            mc_rmse_angle(mc_run) = NaN;
            mc_success_rate(mc_run) = 0;
        else
            % 排序以匹配真实值
            est_angles = [estimated_theta; estimated_phi];
            [~, sort_idx] = sort(est_angles(1, :)); % 按 Theta 排序
            sorted_est = est_angles(:, sort_idx);
            
            diff_theta = abs(sorted_est(1,:) - theta_true);
            diff_phi   = abs(sorted_est(2,:) - phi_true);
            
            if all(diff_theta < angle_thresh) && all(diff_phi < angle_thresh)
                mc_rmse_angle(mc_run) =  (mean(diff_theta.^2) + mean(diff_phi.^2))/2 ;
                mc_success_rate(mc_run) = 1;
            else
                mc_rmse_angle(mc_run) = NaN;
                mc_success_rate(mc_run) = 0;
            end
        end
    end
    
    avg_rmse_angle_sst(snr_idx) = sqrt(mean(mc_rmse_angle, 'omitnan'));
    avg_successrate_sst(snr_idx) = sum(mc_success_rate) / MC_runs;
    
    fprintf('  RMSE DoA: %.4f degrees, Success Rate: %.2f\n', ...
        avg_rmse_angle_sst(snr_idx), avg_successrate_sst(snr_idx));
end

% =========================================================================
% 绘图
% =========================================================================
figure;
semilogy(SNR_values, avg_rmse_angle_sst, '-s', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
grid on;
xlabel('SNR (dB)');
ylabel('RMSE (degrees)');
title('DoA Estimation RMSE (2D Spatial Smoothing MUSIC)');

figure;
plot(SNR_values, avg_successrate_sst, '-^', 'LineWidth', 1.5, 'MarkerSize', 8);
grid on;
ylim([0 1.1]);
xlabel('SNR (dB)');
ylabel('Probability of Resolution');
title('Success Rate vs. SNR');
