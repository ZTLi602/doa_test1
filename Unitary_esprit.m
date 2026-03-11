
clear all
close all
M = 8;               % ÕóÔªÊý 
dx=-(M-1)/2:(M-1)/2;     % 
% dy=-(N-1)/2:(N-1)/2;
K = 3;              % number of DOA
theta = [10 20 30];  
phi = [20 25 15];% DOA
snr = 20;              % input SNR (dB)
L = 200;                % ¿ìÅÄÊý

A0=exp(1j*pi*dx.'*(sind(theta).*cosd(phi)));       
A1=exp(1j*pi*dx.'*(sind(theta).*sind(phi)));%%%% direction matrix
S=randn(K,L);
X0=khatriRao(A1,A0);
% for i=1:K
%     A(:,i)=exp(1j*pi*)
% 

X=awgn(X0*S,snr,'measured');          %64*200
J1=eye(M-1,M);      % 7*8 Ç°7ÁÐ
J2=rot90(J1,2);     % 7*8 ºó7ÁÐ
Q=qq(M);            % 8*8 ÓÏ¾ØÕó
Y=kron(Q',Q')*X;        %×ª»¯ÎªÊµÖµ½ÓÊÕÐÅºÅ
Q0=qq(M-1);         % 7*7 ÓÏ¾ØÕó
K1=real(Q0'*J2*Q);
K2=imag(Q0'*J2*Q);
I=eye(M);
Ku1=kron(I,K1);
Ku2=kron(I,K2);
Kv1=kron(K1,I);
Kv2=kron(K2,I);
E=[real(Y),imag(Y)];
Ey=E*E'/L;          %ÊµÖµÐ­·½²î¾ØÕó 64*64
[V,D]=eig(Ey);
EVAs =diag(D).';
[EVAs,I0] = sort(EVAs);
EVAs=fliplr(EVAs);
EVs=fliplr(V(:,I0));
Es=EVs(:,1:K);      %ÐÅºÅ×Ó¿Õ¼ä 64*3
fiu=pinv(Ku1*Es)*Ku2*Es;
fiv=pinv(Kv1*Es)*Kv2*Es;
F=fiu+j*fiv;
[VV,DD]=eig(F);
EVA = diag(DD).';
u=2*atan(real(EVA))/pi;       %sind(theta)*cosd(phi)  
v=2*atan(imag(EVA))/pi;       %sind(theta)*cosd(phi)
theta_es=asind(sqrt(u.^2+v.^2))
phi_es=atand(v./u)


