%EJERCICIO INTEGRADOR 1

clc,clear;

K = [
1 0 0 0 0 0 0 0 0
-1 3 -1 0 0 0 0 0 0
0 -1 3 -1 0 0 0 0 0
0 0 -1 3 -1 0 0 0 0
0 0 0 -1 3 -1 0 0 0
0 0 0 0 -1 3 -1 0 0
0 0 0 0 0 -1 3 -1 0
0 0 0 0 0 0 -1 3 -1
0 0 0 0 0 0 -0.5 2 -1.5
];

p = [50;5;5;5;5;5;5;5;0];

tolerancia = 10^-3;
iter_max = 500;
iter = 0;

u = zeros(9,1);

error = 1;

H = zeros(9);

for i=1:9
  H(i,i) = 1/K(i,i);
endfor

while (error>tolerancia || iter>iter_max)
  r = -K*u+p;
  u = u+H*r;
  error = norm(r,inf);
  iter++;
endwhile

%Valores de u
disp(["u(0) = ", num2str(u(1))])
disp(["u(L/2) = ", num2str(u(5))])
disp(["u(L) = ", num2str(u(9))])

%Integral
u2 = u.^2;
ud = zeros(length(u),1);
h = (9-1)/8;

for i=1:length(u);
  if (i==1)
    ud(i) = (-3*u(i)+4*u(i)-u(i))/(2*h);
  elseif (i==length(u))
    ud(i) = (3*u(i)-4*u(i)+u(i))/(2*h);
  else
    ud(i) = (u(i+1)-u(i-1))/(2*h);
  endif
endfor

ud2 = ud.^2;

e = ud2+u;

I = e(1)+e(end);

for i=2:length(e)-1
  if (mod(i,2) == 0)
    I += 4*e(i);
  else
    I += 2*e(i);
  endif
endfor

I *= h/3;

disp(["\nLa integral es: ",num2str(I)]);

%Minimos cuadrados
x = 1:h:9;
len_x = length(x);
M = zeros(len_x,3);

for i=1:len_x
  M(i,1) = 1;
  M(i,2) = 1/ x(i);
  M(i,3) = 1/(x(i)^2);
endfor

coeficientes = (M'*M)\(M'*u);

disp(["\nEl coeficiente A es: ", num2str(coeficientes(1))]);
disp(["El coeficiente B es: ", num2str(coeficientes(2))]);
disp(["El coeficiente C es: ", num2str(coeficientes(3))]);

um = M*coeficientes;

disp([um,u]);

figure(1)
plot(x,u);

figure(2)
plot(x,um);

%Error global
N = [2;4;8;16];

Ein = [552.96;786.35;981.61;1027.3];

P = zeros(length(N),3);

for i=1:length(N)
  P(i,1) = 1;
  P(i,2) = 1/ N(i);
  P(i,3) = 1/(N(i)^2);
endfor

coeficientes2 = (P'*P)\(P'*Ein);
disp(["\nEl coeficiente A (EG) es: ", num2str(coeficientes2(1))]);
disp(["El coeficiente B (EG) es: ", num2str(coeficientes2(2))]);
disp(["El coeficiente C (EG) es: ", num2str(coeficientes2(3))]);

um2 = P*coeficientes2;

%Econ = A
error = (abs(Ein(3)-coeficientes2(1)))/coeficientes2(1);

disp(["\nEl error global es: ", num2str(error)]);

disp([Ein,um2]);
