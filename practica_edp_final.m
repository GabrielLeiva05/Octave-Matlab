%PRACTICA MODELO FINAL - EDP

clc, clear;

%0<=x<=1

L = 1-0;
N = 4; %5 puntos, 4 intervalos

h = L/N;

x = 0:h:1;

nodos_interiores = N-1; %Conocemos los extremos

%Creamos la matriz M
M = zeros(nodos_interiores);

for i=1:nodos_interiores
  M(i,i) = x(i+1)^2;
endfor

%Creamos la matriz K
K = zeros(nodos_interiores);

for i=1:nodos_interiores
  K(i,i) = 384;
endfor

for i=1:nodos_interiores-1
  K(i,i+1) = -192;
  K(i+1,i) = -192;
endfor

disp("La matriz M es: ");
disp(M);
disp("La matriz K es: ");
disp(K);

%Condicion inicial 1

u0 = zeros(nodos_interiores,1);

for i=1:nodos_interiores
  u0(i) = sin(pi*x(i+1));
endfor

%Condicion inicial 2

v0 = 3*ones(nodos_interiores,1);

%A partir de aca aplicamos diferencia central
dt = 0.01;
t = 0:dt:1;

long_t = length(t);

inv_M = inv(M);
udd0 = inv_M*(-K*u0);

u_ant = u0+dt*v0+((dt^2)/2)*udd0;

%Calculamos G, D y H
G = inv_M;

D = G*(2*M-(dt^2)*K);

H = G*(-M);

%Preparamos el bucle
u_sig = zeros(nodos_interiores, long_t);

u_sig(:,1) = u0;

for i=2:long_t
  u_sig(:,i) = D*u_sig(:,i-1) + H*u_ant;
  u_ant = u_sig(:,i-1);
endfor

plot(t, u_sig);
