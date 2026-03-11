clc
clear all
close all

%% 各项参数设置
M=7;
N=5;
SNR=10;
theta=[10 20];                          %信号源角度
s=length(theta);
d1=[0-(M-1)/2*N:N:(M-1)/2*N];         %阵元位置向量
d2=[0+M/2:M:(N-1)*M+M/2];
T=200;                                      %快拍数

%% 信号建模
S=randn(s,T)+i*randn(s,T);                  %信号源
A1=[];
A2=[];
for i=1:s
    A1(i,:)=exp(-1j*pi*d1*sind(theta(i)));
    A2(i,:)=exp(-1j*pi*d2*sind(theta(i)));
    a(i)=N*pi*sind(theta(i));               %α和β
    b(i)=M*pi*sind(theta(i));
end
A1=A1';
A2=A2';
x1=A1*S;
x1=awgn(x1,SNR,'measured');
x2=A2*S;
x2=awgn(x2,SNR,'measured');
R=x1*x2'/T;                                 %7*5矩阵

%% 酉矩阵
%通过酉矩阵变换把方向矩阵变成实值矩阵，降低计算量
%%%子阵2孔径扩展
Qm=Qq(M);
H1=Qm'*A1;      %子阵1的实值方向矩阵
Rc=Qm'*R;
IIn=fliplr(eye(N));
Rz=[conj(Rc)*IIn Rc];       %扩展矩阵
AE2=[A2'*IIn A2.'].';       %可视为扩展的方向矩阵，由A2及其对称阵构成，是一个2N长阵列
Q2n=Qq(2*N);
H2=Q2n'*AE2;                %实值化
Rt=real(Rz*Q2n);            %使用酉矩阵 Q2n 将 Rz 转换为实值矩阵 Rt，并得到扩展后的方向矩阵 H2
%%%子阵1孔径扩展
% J1=[eye(2*N-1),zeros(2*N-1)];             %？没用到？
J2=[zeros(2*N-1,1),eye(2*N-1)];         %选择矩阵J2
K=Qq(2*N-1)'*J2*Qq(2*N);
K1=real(K);                             %得到实值形式的选择矩阵K1,K2
K2=imag(K);
for i=1:s
w(i)=tan(b(i)/2);
end
ww=diag(w);                             %式中Ω矩阵
Rf=[Rt*K1';Rt*K2'];         %最终扩展矩阵Rf
H=[H1;H1*ww];               %子阵1的2M长扩展阵列?有什么用

%% 基于酉根MUSIC的DOA估计
[U,D,V]=svd(Rf);            %奇异值分解
Un=U(:,s+1:end);            %取噪声子空间
for i=1:121
    theta(i)=(i-61)/2;
    a(i)=N*pi*sind(theta(i));

        Aa=exp(1j*d1*N*pi*sind(theta(i)));  %文中式子的a1(α)

    h1=Qm'*(Aa.');
    H1=[h1;h1*tan(-a(i)*M/N/2)];
    P(i)=1/(H1'*Un*Un'*H1);    
    
end
% plot(theta,P);


%%%%%%%%%文中处理方法
Un1=Un(1:M,:);Un2=Un(M+1:end,:);
G1=Un1*Un1';G2=Un1*Un2';G3=Un2*Un1';G4=Un2*Un2';       
GQ1=Qm*G1*Qm';GQ2=Qm*G2*Qm';GQ3=Qm*G3*Qm';GQ4=Qm*G4*Qm';        %实值矩阵
for i=1:81
    ax=(i-41)/2;
    a=N*pi*sind(ax);
    z=exp(1j*a);
    A11=exp(-1j*pi*d1*sind(ax))*(z^((M-1)/2));

F=[];
F(1,1)=A11*GQ1*A11.';
F(1,2)=A11*GQ2*A11.';
F(2,1)=A11*GQ3*A11.';
F(2,2)=A11*GQ4*A11.';
detF=det(F);
if detF==0
sol=solve(detF==0,F(1,1));
disp(sol);
end
end

function Q=Qq(N)            %定义酉矩阵
if mod(N,2)==1
    q=(N-1)/2;
    Iq=eye(q);
    II=fliplr(Iq);
    Q=sqrt(1/2)*[Iq,zeros(q,1),1j*Iq;zeros(1,q),sqrt(2),zeros(1,q);II,zeros(q,1),-1j*II];
else
    q=N/2;
    Iq=eye(q);
    II=fliplr(Iq);
    Q=sqrt(1/2)*[Iq,1j*Iq;II,-1j*II];
end
end