%MODELO FINAL - EDP3 con RK2

clc, clear;

function rdo = f(Y, K, M, inv_M)
  u = Y(1:3);

  v = Y(4:6);

  rdo = [v;
         inv_M*(-K*u)];
endfunction

%0<=x<=1
L = 1-0;
N = 4; %5 puntos, 4 intervalos

h = L/N;

x = 0:h:1;

nodos_interiores = N-1;

%Creamos la matriz M
M = zeros(nodos_interiores);

for i=1:nodos_interiores
  M(i,i) = 2+(x(i+1))^2;
endfor

%Creamos la matriz K
K = zeros(nodos_interiores);

for i=1:nodos_interiores
  K(i,i) = 160;
endfor

for i=1:nodos_interiores-1
  K(i,i+1) = -80;
  K(i+1,i) = -80;
endfor

disp("La matriz M es: ");
disp(M);
disp("La matriz K es: ");
disp(K);

%Condicion inicial 1
u0 = zeros(nodos_interiores,1);

for i=1:nodos_interiores
  u0(i) = x(i+1)*(1-x(i+1));
endfor

%Condicion inicial 2
v0 = ones(nodos_interiores,1);

%A partir de ahora resolvemos con RK2 reduciendo el orden del
% sistema MÜ+KU = 0
inv_M = inv(M);

dt = 0.01;
t = 0:dt:1;

len_t = length(t);

Y = zeros(6,len_t);

Y(1:3,1) = u0;
Y(4:6,1) = v0;

omega = 0.5;

%Aplicamos rk2
for i=2:len_t
  k1 = dt*f(Y(:,i-1), M, K, inv_M);
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1) +k1/(2*omega);
  k2 = dt*f(yg,M,K,inv_M);
  Y(:,i) = Y(:,i-1) + (1-omega)*k1 + omega*k2;
endfor

plot(t, Y(:,:));

