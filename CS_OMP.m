%Author:Poulen
%Data : 2023.6.12
%Algorithm simulation: OMP-CS Algorithm
 
%该算法是基于（正交匹配追踪算法）OMP压缩感知信号重构算法的DOA估计方法
 
clear 
close all;
clc;
 
%产生信号
%仿真初始值设定
M=16;        %阵元单元
c=3e8;       %光速
f0=77e9;     %初始频率
lambda=c/f0; %波长
slope=30e12; %调频斜率
time=60e-6;  %60us
d=0:lambda/2:(M-1)*lambda/2;%阵列天线
thita=[-10,20];%波达方向
K = length(thita); 
 
%产生原始信号
N=1;%选取单个信号快拍
t=linspace(0,time,N);
 
A=zeros(M,K);%导向向量空间 M*K
S=zeros(K,N);%信号空间
 
St = exp(1j*2*pi*(f0*t(:)+1/2*slope*t(:).^2));
f = 100+f0; %非相干信号的频率
for i = 1:K
    A(:,i) = exp(-1j*2*pi/lambda*d(:)*sind(thita(i)));
%     S(i,:) = St;
    S(i,:) = exp(1j*2*pi*f*t(:));
    f = 1000+f;
end
S = A*S; %产生阵列接收数据
 
%向数据添加白噪声
SNR = 30; %单位dB
S = S +(randn(size(S)).*std(S))/db2mag(SNR);
 
%算法步骤：
%%%%%%%%%%%%%%%%
%step 1: 生成冗余矩阵G,使得信号满足稀疏重建的,包含了DOA方向的所有可能的角
%step 2: 信号重构，关于压缩感知信号重构的方法多种多样，在本次demo中选取了正交匹配追踪算法重构稀疏信号
%%%%%%%%%%%%%%%%
 
%生成过完备冗余字典矩阵，即感知矩阵，其包含所有可能的DOA
 
scale = -60:59; %所有可能的角度
G = zeros(M,length(scale)); %感知矩阵
output = zeros(length(scale),1);
for i=1:length(scale)
    G(:,i) = exp(-1j*2*pi/lambda*d(:)*sind(scale(i)));
end
 
%设置初值
K_Sparse = 5; %稀疏度   注意：该稀疏度可随意更改，这里我直接选用为仿真的信源数
r = S;        %残差
R = [];       %原子集
umax_index = [];
%OPM算法信号重构过程
for t=1:K_Sparse
    u = abs(G' * r); 
    temp=find(u==max(u));
    umax_index = [umax_index,temp];
    R = [R,G(:,temp)];
    x = pinv(R)*S ;
    r = S - R * x;
end
output(umax_index) = x; %重构K-sprase信号
 
figure;
plot(scale,abs(output),'LineWidth',1.6,'Color',[0 0 0]);
xlabel('AngleRange(°)');
ylabel('Amplitude(dB)');
title('OMP-CS Algorithm');
legend([' K-Sparse = ' num2str(K_Sparse) ' ']);
 
%基于压缩感知DOA估计方法
%在低信噪比是，DOA估计误差较大
%该方法与传统的MUSIC、ESPRITzi子空间的方法相比，该方法对信源数的正确估计依赖不强，注意：只有在信源估计数量
%大于信源数量时依赖才不强，反之则可能直接丢失信号