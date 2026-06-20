%MODELO FINAL - EDP2

clc, clear;

%0<=x<=2
L = 2-0;
N = 4; %5 puntos, 4 intervalos

h = L/N

x = 0:h:2;

nodos_interiores = N-1;

%Creamos la matriz M
M = zeros(nodos_interiores);

for i=1:nodos_interiores
  M(i,i) = 1+x(i+1);
endfor

%Creamos la matriz K
K = zeros(nodos_interiores);

for i=1:nodos_interiores
  K(i,i) = 32;
endfor

for i=1:nodos_interiores-1
  K(i,i+1) = -16;
  K(i+1,i) = -16;
endfor

disp("La matriz M es: ");
disp(M);
disp("La matriz K es: ");
disp(K);

%Condicion inicial 1
u0 = zeros(nodos_interiores,1);

for i=1:nodos_interiores
  u0(i)= sin((pi*x(i+1))/2);
endfor

%Condicion inicial 2
v0 = 2*ones(nodos_interiores,1);

%A partir de ahora aplicamos diferencia central para resolver MÜ+KU = 0
dt = 0.01;
t = 0:dt:2;

len_t = length(t);

inv_M = inv(M);
udd0 = inv_M*(-K*u0);

u_ant = u0+dt*v0+((dt^2)/2)*udd0;

%Creamos las matrices G, D y H
G = inv_M;

D = G*(2*M - (dt^2)*K);

H = G*(-M);

%Preparamos el bucle
u_sig = zeros(nodos_interiores, len_t);

u_sig(:,1) = u0;

for i=2:len_t
  u_sig(:,i) = D*u_sig(:,i-1)+H*u_ant;
  u_ant = u_sig(:,i-1);
endfor

plot(t,u_sig);
