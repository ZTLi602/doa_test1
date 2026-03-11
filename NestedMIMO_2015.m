
clear ;
close all;
clc ;
%% 参数设置
K=9;                                         %总阵元数量
if mod(K,2)==1
    M=(K-1)/2; N=(K+1)/2;                    %发射、接收阵元数量
else
    M=K/2; N=K/2;   
end
% s=40;                                        %信源数
% theta=round(linspace(-60,60,s));                    %均匀分布
theta=[-30 -20 30 40 45];
s=length(theta);                              %RMSE计算用数据集

T=1000;                                       %快照
if mod(M,2)==1                                %接收阵列的阵列间距D=fm
    D=(M+1)^2/2-1;
else
    D=M^2/2+M-1;
end
% d=[0:dd:dd*(M-1),0:dd*D:dd*D*(N-1)];       
%% 发射/接收嵌套阵列设计
a=[0 1 2 5];                            %发射嵌套阵列M个，阵列空间lm=5
b=[0 1 2 5 8];                          %接收嵌套阵列N个，ln=8；均由根据阵元数量决定，也可以视为天线位置
ab=unique([a,b*D]);
su=[];
DCSC=[];
for i=1:M
    for j=1:N
        su(i,j)=a(i)+b(j)*D;
    end
end
SUM=reshape(su,[],1);
n=length(SUM);

for i=1:n
    for j=1:n
        DCSC(i,j)=SUM(i)-SUM(j);
    end
end   
dcsc=reshape(DCSC,[],1);
DC=unique(dcsc);                        %去冗余，发现DC阵列孔径是93，且为无孔ULA
C=findPositions(DCSC,DC);
%% 信号模型

circle=100;
snr=-10:5:20;
RMSE=zeros(1,length(snr));
for r=1:length(snr)
    SNR=snr(r);
    rmse=zeros();
% SNR=10;
for cir=1:circle                        %RMSE计算
S=randn(s,T);
A=exp(-1j*pi*SUM*sind(theta));
x=A*S;
X=awgn(x,SNR,'measured');
R=X*X'/T;
z=getValues(R,C);         %从
%% 空间平滑处理
L=(length(DC)+1)/2;       %自由度
P = L;           % 单个子阵列中的阵元数
L_SS=L;          %子阵数,按文中图片设置的
z_ss=zeros(P,L_SS);
for j=1:L_SS
    z_ss(:,j)=z(L+1-j:2*L-j,1);
end
R_ss=zeros(P,P);
for j=1:L_SS
    R_ss=R_ss+z_ss(:,j)*z_ss(:,j)';
end
Rv=sqrtm(R_ss/L_SS);             %Rv是托普利兹/厄米特矩阵，半正定sqrtm取算术平方根

[V,D1]=eig(Rv);
[~,I]=sort(diag(D1));
V=fliplr(V(:,I));
En=V(:,s+1:end);
%% 绘图
su=[];
angle = -90:0.01:90;
for i = 1:length(angle)
    aa = exp(-1j*pi*(0:size(Rv,1)-1)'*sind(angle(i)));
    Pmusic(i) = 1/(aa'*En*En'*aa);
end
Pmusic=abs(Pmusic);
Pmusic=10*log10(Pmusic);

[peak,idx]=findpeaks(Pmusic);
[peak, I_m] = sort(peak, 'descend');    % 峰值降序排序
idx = idx(I_m);
phi=angle(sort(idx(1:s)));   % 估计方向
rmse(cir)=sum((theta-phi).^2)/s;
end
RMSE(r)=sum(rmse)/circle;
RMSE(r)=sqrt(RMSE(r));
end
h=plot(angle,Pmusic,'Linewidth',1.2);xlabel('入射角/(degree)');ylabel('空间谱/(dB)');
hold on; 
for i = 1:length(theta)
    xline(theta(i), '--r'); % 红色虚线表示真实角度
end
hold off; % 结束多图层绘制模式
grid on
figure;
semilogy(snr,RMSE,'-o');grid on;yticks([10^-2 10^-1,10^0]);ylim([10^-2,10^0]);xlabel('SNR/dB');ylabel('RMSE/degrees');
