%INTEGRADOR 3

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

function rdo = rk2(t, z)
  K = (1/50)*[-2 1 0 0 0 0;
              1 -2 1 0 0 0;
              0 1 -2 1 0 0;
              0 0 1 -2 1 0;
              0 0 0 1 -2 1;
              0 0 0 0 (2/3) (-2/3)];

  p = (1/50)*[1;0;0;0;0;0];

  rdo = K*z+p*g(t);
endfunction

L = 80;
x1 = 10;
h = (L-x1)/7; %7 por la cantidad de intervalos totales.

x = x1:h:L;

dt = 22.5;
t = 0:dt:6*750;

len_x = length(x);
len_t = length(t);

z0 = zeros(6,1);

Y = zeros(6,len_t);
Y(:,1) = z0;

omega = 0.5;

for i=2:len_t
  k1 = dt*rk2(t(i-1),Y(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1)+k1/(2*omega);
  k2 = dt*rk2(xg,yg);
  Y(:,i) = Y(:,i-1)+(1-omega)*k1+omega*k2;
endfor

u4 = Y(3,:);

figure(1)
plot(t,u4);

%valores en ts=3*td
ts = ((3*750)/dt)+1;
u = [g(t(ts));
     Y(:,ts);
     (4*Y(6,ts)-Y(5,ts))/3];

disp("Los valores de u son: ");
disp(u);

%aproximacion con minimos cuadrados
M = zeros(len_x,3);

for i=1:len_x
  M(i,1) = 1;
  M(i,2) = 1/x(i);
  M(i,3) = 1/(x(i))^2;
endfor

coeficientes = (M'*M)\(M'*u);

um = M*coeficientes;

disp("La aproximación de minimos cuadrados es: ");
disp(um);
disp("Con los coeficientes A, B y C: ");
disp(coeficientes);

%cuadrado de la norma
r = u-um;
norma_r = norm(r);
r2 = norma_r^2;

disp("La norma al cuadrado es: ");
disp(r2);
