clear all
clc
%% 默认参数设置
% theta = [15 30 45];
theta=[-50 -10 0 15];
K = length(theta);           %信源数
N=4;             %子阵1
M=4;             %子阵2
T = N+M;         %阵元数8
lenda=1;
d_1=lenda/2;                
d1 = [0:N-1,N:N+1:M*N+N-1];        % 加上阵元间距的阵元序列
L=1000;                 % 快拍数
s = randn(K,L);         % 信号矩阵
SNR = 10;
d=-90:0.01:90;

%% 构建信号模型
A1=exp(-1i*2*pi*d1'*d_1*sind(theta)/lenda);          % 导向矩阵,2*d_1/lenda=1省略
x = A1*s;
X = awgn(x,SNR,'measured');
Rx = X*X'/L;                 % 协方差矩阵
z=reshape(Rx,[],1);          % 矢量化

%% 排序去冗余
 for j=1:T
        B1(1+(j-1)*T:j*T)=d1(j)-d1(:);       % 差阵列（包含重复项） 矩阵Bll
 end
 b=[];
 n=0;
 for m=1:T*T
     if(find(b==B1(m)))
     z(m-n,:)=[];
     n=n+1;
     else
      b=[b,B1(m)];
     end
 end
% b = unique(B11); % 直接使用unique函数去除重复元素？？？有问题，去不完全

[B,I]=sort(b);               % b为差阵列（去除重复项）
I=fliplr(I);
z1=z(I,:);
     
%% 空间平滑
Rz=z1*z1'/L;
Nn = (T*T+2*T)/4-1;
Nk = (T*T+2*T)/4;
Rxx=zeros(Nk,Nk);
for  in=1:Nn
    Rxx=Rxx+Rz(in:in+Nk-1,in:in+Nk-1);
end
Rxx=sqrtm(Rxx/Nk);

%% 特征分解
[V,D]=eigenshuffle(Rxx);
Un=V(:,K+1:end);    %%%%噪声子空间
for m=1:length(d)
    a2=exp(-1i*pi*sind(d(m))*[0:T*T/4+T/2-1]');
%     a2=exp(-i*2*pi*d_l*(d1'*sin(d(m))));
    p(m)=1/(a2'*Un*Un'*a2);
   
end
% p=10*log10(abs(p)/max(abs(p)));
P2=abs(p)/max(abs(p));

%% 绘制MUSIC谱图
figure;
plot(d, P2, 'LineWidth', 1.5);
grid minor;
grid on;

