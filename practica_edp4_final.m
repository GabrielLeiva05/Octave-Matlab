%MODELO FINAL - EDP4

clc, clear;

function euler = fun(U, inv_M, K, f)
  euler = inv_M*K*U+inv_M*f;
endfunction


%0<=x<=1
L = 1-0;
N = 4; %Si hay 4 intervalos, hay 5 puntos.

h = L/N;

x = 0:h:1; %x representa los 5 nodos.

disp("El valor de h es: ");
disp(h);
disp("Los nodos x son: ");
disp(x);

nodos_interiores = N-1;
%Construimos la matriz M (acompaña al tiempo)
M = zeros(nodos_interiores);

for i=1:nodos_interiores
  M(i,i) = 1;
endfor

%Construimos la matriz K (acompaña la segunda derivada respecto a x)
K = zeros(nodos_interiores);

for i=1:nodos_interiores
  K(i,i) = -16;
endfor

for i=1:nodos_interiores-1
  K(i,i+1) = 8;
  K(i+1,i) = 8;
endfor

%Construimos la matriz C (acompaña la primera derivada respecto a x)
C = zeros(nodos_interiores);

for i=1:nodos_interiores
  if (i>1)
    C(i,i-1) = 4;
  endif
  if (i<nodos_interiores)
    C(i,i+1) = -4;
  endif
endfor

%Construimos el vector f
f = zeros(nodos_interiores,1);

for i=1:nodos_interiores
  f(i) = sin(pi*x(i+1));
endfor

disp("La matriz M es: ");
disp(M);
disp("La matriz K es: ");
disp(K);
disp("La matriz C es: ");
disp(C);
disp("El vector f es: ");
disp(f);

%Condicion inicial 1
u0 = zeros(nodos_interiores,1);

for i=1:nodos_interiores
  u0(i) = x(i+1)*(1-x(i+1));
endfor

%El sistema en forma estandar queda: M^(-1)KU+M^(-1)f
%A partir de acá resolvemos con euler
inv_M = inv(M);

dt = 0.05;
t = 0:dt:1;

len_t = length(t);
Y = zeros(nodos_interiores, len_t);

Y(:,1) = u0;

%Aplicamos euler
for i=2:len_t
  Y(:,i) = Y(:,i-1)+dt*fun(Y(:,i-1),inv_M, K, f);
endfor

figure(1)
plot(t,Y(1,:));

figure(2)
plot(t,Y(2,:));

figure(3)
plot(t,Y(3,:));

%Aplicamos rk2

Y_rk2 = zeros(nodos_interiores,len_t);

Y_rk2(:,1) = u0;

omega = 0.5;

for i=2:len_t
  k1 = dt*fun(Y_rk2(:,i-1),inv_M, K, f);
  yg = Y_rk2(:,i-1)+k1/(2*omega);
  k2 = dt*fun(yg,inv_M,K,f);
  Y_rk2(:,i) = Y_rk2(:,i-1)+(1-omega)*k1+omega*k2;
endfor

figure(4)
plot(t,Y_rk2(1,:));

figure(5)
plot(t,Y_rk2(2,:));

figure(6)
plot(t,Y_rk2(3,:));

%Comparacion entre euler y rk2 en el instante t=1

inst = (1/dt)+1;
inst_euler = Y(:,inst);
inst_rk2 = Y_rk2(:,inst);

disp("La solución euler en t=1 es: ");
disp(inst_euler);
disp("La solución rk2 en t=1 es: ");
disp(inst_rk2);

error = norm(inst_euler,inf)-norm(inst_rk2,inf)
