
clear
close all;
clc
 
Nx  =   5;
Ny  =    3;
lambda = 1;    %% 波长
deta   =  lambda/2;    %% 天线间隔
dx     = 0:deta:(Nx-1)*deta; 
dy     = 0:deta:(Ny-1)*deta; 
L = 1000;     %% 信号采样长度
 
source = [  30,20;
            20,80]; %% 波达方向(方位向，俯仰向

K = size(source,1);
Ax = zeros(Nx,K);
Ay = zeros(Ny,K);
for i = 1:K
    Ax(:,i) = exp(1j*2*pi/lambda*dx(:)*cosd(source(i,1))*sind(source(i,2)));
    Ay(:,i) = exp(1j*2*pi/lambda*dy(:)*sind(source(i,1))*sind(source(i,2)));
end
 
S = (randn(K,L)+1j* randn(K,L))/sqrt(2);  %产生随机信号
A = [Ax.' Ay.'].';               %合并x、y轴方向上的导向矢量
Z = A*S;                         %L型阵列接收的数据

 
%%  加入噪声
SNR = 10; %单位dB
X = awgn(Z,SNR,'measured');


% 
R = (1/L)*X*X';       %20*20
[V,D] = eigenshuffle(R);
Un=V(:,K+1:end);            %20*17
 
Azimuth = 0:0.1:60;
Pitch   = 0:0.1:90;
P2D = zeros(length(Azimuth),length(Pitch));
for n = 1:length(Azimuth)
    for m = 1:length(Pitch)
        ax = exp(1j*2*pi/lambda*dx(:)*cosd(Azimuth(n))*sind(Pitch(m)));     %12*1
        ay = exp(1j*2*pi/lambda*dy(:)*sind(Azimuth(n))*sind(Pitch(m)));     %8*1
        a  = [ax.' ay.'].';     %20*1
        P2D(n,m) = 1/(a'*(Un*Un')*a);
    end
end
Pazimuth = sum(abs(P2D),2); 
Ppitch   = sum(abs(P2D),1);
 
%%  方位-俯仰向2D图
figure;
mesh(Pitch,Azimuth,db(P2D));
xlabel('Pitch(°)');
ylabel('Azimuth(°)');
title('方位-俯仰向图');
 
%%  绘制方位向剖面
figure;
plot(Azimuth,db(Pazimuth),'LineWidth',1.5);
title('目标方位角剖面');
xlabel('Azimuth(°)');
ylabel('幅度(dB)');
 aaa=findpeaks(db(Pazimuth));
%%  绘制俯仰向剖面
figure;
plot(Pitch,db(Ppitch),'LineWidth',1.5);
title('目标俯仰角剖面');
xlabel('Azimuth(°)');
ylabel('幅度(dB)');