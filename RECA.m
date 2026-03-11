close all
clear
clc
%% 参数设置
Q=10;                                     %循环次数
N = 4;                                     
M = 3;                        
d = 0.5;                                 
P = N+2*M-1;     
B=100;
C1=0.3*exp(1j*pi/3);                       %互耦系数
SNR = -5;
s=11;                                      %信源数
range=60
theta=linspace(-range,range,s);
% theta = [-60 -45 -35 -20 -10 0 10 20 30 40 50];                %角度
% s = length(theta);                                                %信源数量
T = 500;                                   %快拍数
% coef = randn(s,1) + 1j*randn(s,1);
% sig = randn(1,T) + 1j*randn(1,T);                     % 构造K个相干的信号
% source= coef*sig;  
source=randn(s,T)+j*randn(s,T);

%% RECA
L=M+N;
a=floor(M/2);
R1=(0:N-1)*M;
R2=(0:2*M-2-a)*N+L+(N-1)*M;
R3=N-M;
R=union(R1,R2);
R=union(R,R3);
for i=1:P
    for j=1:P
        DIF_R(i,j)=R(i)-R(j);
    end
end
DIF_R=reshape(DIF_R,1,[]);
MAX_R = round(max(DIF_R));
MIN_R = round(min(DIF_R));                         %取整
w_R = zeros(1,MAX_R-MIN_R+1);
for i = 1:length(DIF_R)
    w_R(DIF_R(i)+abs(MIN_R)+1) = w_R(DIF_R(i)+abs(MIN_R)+1)+1;
end                                                %权重
DIF_R=unique(DIF_R);


%%%%%%%%%%%%%%% RECA 
RMSEQ=0;
for q=1:Q
A=exp(-1j*pi*DIF_R'*sind(theta));
xr=A*source;
XR=awgn(xr,SNR,'measured');
Rx=XR*XR'/T;

%% 耦合影响
for i=1:length(DIF_R)
    for j=1:length(DIF_R)
        n=abs(DIF_R(i)-DIF_R(j));
        if (1<=n)&&(n<=B)
            C(i,j)=C1*exp(-1j*(n-1)*pi/8)/n;
        else if n==0
                C(i,j)=1;
            else
            C(i,j)=0;
            end
        end
    end
end

L1=norm((C-diag(C)),'fro');
L2=norm(C,'fro');
L=L1/L2;


Pf=length(DIF_R)-s-1;                            %前向空间平滑Pf=35
Lf=length(DIF_R)-Pf+1;                         % Pf,Lf均需要大于等于信源数s
%前向空间平滑FSS
Rf = zeros(Pf, Pf);
for i = 1:Lf
    Rf = Rf + Rx(i:i+Pf-1, i:i+Pf-1);
end
%后向空间平滑 BSS
Rb = zeros(Pf, Pf);
J = fliplr(eye(length(DIF_R)));                                   % 翻转对角阵
Rj = J*(conj(Rx))*J;
for i = 1:Lf
    Rb = Rb + Rj(i:i+Pf-1, i:i+Pf-1);
end

%前后向空间平滑 FBSS
Rfb = zeros(Pf, Pf);
Rjj = (Rx+Rj)/2;                                       % 利用前面求的Rj
for i = 1:Lf
    Rfb = Rfb + Rjj(i:i+Pf-1, i:i+Pf-1)
end
Rxx=Rfb/Lf;                                             %选平滑方法
DIF_RS=DIF_R(ceil((s+1)/2)+1:length(DIF_R)-ceil((s+1)/2));

[V,D]=eig(Rxx);
[~,I]=sort(diag(D));
Ux=fliplr(V(:,I));
Unx=Ux(:,s+1:length(DIF_RS));

Searchgap=0.1;
ang=(-range:Searchgap:range);
Px=zeros(1,length(ang));
for i=1:length(ang)
    a=exp(-1j*pi*DIF_RS'*sind(ang(i)));
    Px(i)=1/(a'*Unx*Unx'*a);
end
Px=abs(Px);
Px=Px/max(Px);
[pks,locs]=findpeaks(Px);
[pks,id]=sort(pks);
locs=locs(id(end-s+1:end));
THETA=locs*Searchgap-range;
THETA=sort(THETA);
rmse=zeros(1,s);
RMSE=0;
for i=1:s
    rmse(i)=(theta(i)-THETA(i))^2
    RMSE=RMSE+rmse(i);
end
 RMSEQ= RMSEQ+RMSE;
 RMSEQ=sqrt(RMSEQ/Q*s);
end
display(L);
figure()
plot(ang,Px);grid on;title('RECA DOA估计');
display(THETA);
%% 权重画图
% figure()
% stem(MIN_R:MAX_R,w_R);
% grid on;
% xlabel("位置");
% ylabel("重复次数（权重）");
% title("RECA 权重")