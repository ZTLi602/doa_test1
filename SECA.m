close all
clear
clc
%% 参数设置
Q=10;                                     %循环次数
N = 4;                                     
M = 3;                        
d = 0.5;                                 
P = N+2*M-1;     
S1=(-(N-1):-1)*M;
aa=floor(M/2);
S2=union((-aa:0)*N,(1:2*M-1-aa)*N);
S=union(S1,S2);
B=100;
C1=0.3*exp(1j*pi/3);                       %互耦系数
s=11;  
for k=1:s%信源数
v=-0.2+0.4*(k-1)/10;
theta(k)=v*90;
end
range=20;                                  %估计角度范围
% theta=linspace(-range,range,s);
% theta = [-60 -45 -35 -20 -10 0 10 20 30 40 50];                %角度
% s = length(theta);                                                %信源数量
T = 500;                                   %快拍数
SNR = -5;

%%
for i=1:P
    for j=1:P
        DIF_S(i,j)=S(i)-S(j);
    end
end
DIF_S=reshape(DIF_S,1,[]);
MAX_S = round(max(DIF_S));
MIN_S = round(min(DIF_S));                         %取整
w_S = zeros(1,MAX_S-MIN_S+1);
for i = 1:length(DIF_S)
    w_S(DIF_S(i)+abs(MIN_S)+1) = w_S(DIF_S(i)+abs(MIN_S)+1)+1;
end                                                %权重计算

DIF_S=unique(DIF_S);                               %(-22,22)连续共阵
AS=exp(-1j*pi*DIF_S'*sind(theta));              %信号模型

avg_L=0;
RMSEQ=0;
for q=1:Q
source=randn(s,T)+j*rand(s,T);
xs=AS*source;
XS=awgn(xs,SNR,'measured');
Rx=XS*XS'/T;

%% 耦合影响
for i=1:length(DIF_S)
    for j=1:length(DIF_S)
        n=abs(DIF_S(i)-DIF_S(j));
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
%% 空间平滑
Pf=length(DIF_S)-s-1;                            %前向空间平滑Pf=35
Lf=length(DIF_S)-Pf+1;                         % Pf,Lf均需要大于等于信源数s
%前向空间平滑FSS
Rf = zeros(Pf, Pf);
for i = 1:Lf
    Rf = Rf + Rx(i:i+Pf-1, i:i+Pf-1);
end
%后向空间平滑 BSS
Rb = zeros(Pf, Pf);
J = fliplr(eye(length(DIF_S)));                                   % 翻转对角阵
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
Rx=Rfb/Lf;                                             %选平滑方法
DIF_SS=DIF_S(ceil((s+1)/2)+1:length(DIF_S)-ceil((s+1)/2));


% [U,V,D]=svd(Rx);
[V,D]=eig(Rx);
[~,I]=sort(diag(D));
U=fliplr(V(:,I));
Un=U(:,s+1:length(DIF_SS));
Searchgap=0.1;
ang=(-range:Searchgap:range);
Ps=zeros(1,length(ang));
for i=1:length(ang)
%     a=exp(-1j*pi*(0:size(Rx,1)-1)'*sind(angle(i))); %空间平滑重构后阵元数为Pf
    a=exp(-1j*pi*DIF_SS'*sind(ang(i)));
    Ps(i)=1/(a'*Un*Un'*a);
end
Ps=abs(Ps);
Ps=Ps/max(Ps);
[pks,locs]=findpeaks(Ps);
[pks,id]=sort(pks);
locs=locs(id(end-s+1:end));
THETA=locs*Searchgap-range;
THETA=sort(THETA);
% display(THETA);
rmse=zeros(1,s);
RMSE=0;
for i=1:s
    rmse(i)=(theta(i)-THETA(i))^2
    RMSE=RMSE+rmse(i);
end
 RMSEQ= RMSEQ+RMSE;
end
 RMSEQ=sqrt(RMSEQ/(Q*s));
display(RMSEQ);
display(L);



figure()
plot(ang,Ps);grid on;title('SECA DOA估计');

% %% 权重画图
% figure()
% stem(MIN_S:MAX_S,w_S);
% grid on;
% xlabel("位置");
% ylabel("重复次数（权重）");
% title("SECA 权重")

            