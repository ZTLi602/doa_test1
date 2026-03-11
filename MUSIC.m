clear; 
close all;
%%%默认参数设置
T = 6;               % 阵元个数        
M = 5;               % 信源个数
theta = [-60 -30 0 30 60]; % 待估计角度
SNR = 0;            % 信噪比
L = 1000;            % 快拍数

d=0:(T-1);
A=exp(-1i*pi*d'*sind(theta));  %方向矢量套公式，弧度制定义

%% 构建模型     
S=(randn(M,L)+1j*randn(M,L))/sqrt(2);             %信源信号
x=A*S;                    %构造接收信号
X=awgn(x,SNR,'measured'); %将白色高斯噪声添加到信号中
%% 计算协方差矩阵
Rxx=X*X'/L;
[V,D]=eigenshuffle(Rxx);                    %特征值分解，D为对角矩阵,//eig函数对应的矩阵必须是方阵    
En=V(:,M+1:T);                   
 
%% 遍历每个角度，计算空间谱
deg=-90:0.5:90;
for i = 1:length(deg)
    angle=deg(i);
%     phim=deg2rad(angle(i));
    a=exp(-1i*pi*d'*sind(angle)); 
    Pmusic(i)=1/(a'*En*En'*a);       % 谱峰搜索关系式
end
Pmusic=abs(Pmusic);
Pmusic=Pmusic/max(Pmusic);            % 归一化处理
Pmusic=10*log10(abs(Pmusic));
plot(deg,Pmusic,'Linewidth',2);
xlabel('角度');
ylabel('幅值');
title('均匀线性阵列');
grid on;
