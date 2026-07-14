%PRACTICA CON EJERCICIO INTEGRADOR 3

clc, clear;

function rdo = g(t)
  Tr = 300;
  td = 750;

  if (t<td)
    rdo = (Tr/td)*t;
  else
    rdo = Tr;
  endif
endfunction

function rdo = f(t, z)
  K = (1/50)*[-2 1 0 0 0 0;
              1 -2 1 0 0 0;
              0 1 -2 1 0 0;
              0 0 1 -2 1 0;
              0 0 0 1 -2 1;
              0 0 0 0 (2/3) (-2/3)];

  p = (1/50) * [1;0;0;0;0;0];

  rdo = K*z+p*g(t);
endfunction

x1 = 10;
L = 80;
h = (L-x1)/7;

x = x1:h:L;

len_x = length(x);

dt = 22.5;
t = 0:dt:6*750;

len_t = length(t);

z0 = zeros(6,1);

Y = zeros(6,len_t);
Y(:,1) = z0;

omega = 0.5;

%RK2
for i=2:len_t
  k1 = dt*f(t(i-1),Y(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1)+k1/(2*omega);
  k2 = dt*f(xg,yg);
  Y(:,i) = Y(:,i-1)+(1-omega)*k1+omega*k2;
endfor

%Graficamos u4
u4 = Y(3,:);

figure(1)
plot(t,u4);

%Valores de x en ts
ts = ((3*750)/dt)+1;
u = [g(t(ts));
     Y(:,ts);
     (4*Y(6,ts)-Y(5,ts))/3];
disp(u);

%minimos cuadrados
M = zeros(len_x,3);

for i=1:len_x
  M(i,1) = 1;
  M(i,2) = 1/x(i);
  M(i,3) = 1/(x(i))^2;
endfor

coeficientes = (M'*M)\(M'*u);

um = M*coeficientes;
disp("La aproximacion con min cuadrados es: ");
disp(um);

%Cuadrado del residuo
r = u-um;
r2 = norm(r)^2;

disp("el cuadrado de la norma del residuo es: ");
disp(r2);
