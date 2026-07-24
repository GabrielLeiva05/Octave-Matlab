%PRACTICA INTEGRADOR 3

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

  p = (1/50)*[1;0;0;0;0;0];

  rdo = K*z+p*g(t);
endfunction

x1 = 10;
L = 80;
td = 750;
h = (L-x1)/7;

dt = 22.5;
t = 0:dt:6*td;

len_t = length(t);

z0 = zeros(6,1);
Y = zeros(6,len_t);
Y(:,1) = z0;

omega = 0.5;

for i=2:len_t
  k1 = dt*f(t(i-1),Y(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1)+k1/(2*omega);
  k2 = dt*f(xg,yg);
  Y(:,i) = Y(:,i-1)+(1-omega)*k1+omega*k2;
endfor

u4 = Y(3,:);

plot(t,u4);

%Valores en ts = 3*td;
ts = ((3*td)/dt)+1;

u = [g(t(ts));
     Y(:,ts);
     (4*Y(6,ts)-Y(5,ts))/3];

%Aproximacion minimos cuadrados
x = x1:h:L;
M = zeros(length(x),3);

for i=1:length(x)
  M(i,1)=1;
  M(i,2)=1/x(i);
  M(i,3)=1/(x(i))^2;
endfor

coeficientes = (M'*M)\(M'*u);

disp("Los coeficientes son: ");
disp(coeficientes);

um = M*coeficientes;

disp("Um: ");
disp(um);

%Cuadrado de la norma del residuo
r = u-um;
r2 = norm(r)^2;

disp("La norma del residuo al cuadrado es: ");
disp(r2);
