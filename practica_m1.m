%MODELO PRACTICA FINAL - M1

clc,clear;

function rdo = g(t)
  wk = [0.3 0.6 10 15];

  Ck = [15 -15 -5 5];

  rdo = 0;

  for i=1:4
    rdo += Ck(i)*sin(wk(i)*t);
  endfor
endfunction

function rdo = f(t, Y)
  x1 = Y(1);
  x2 = Y(2);
  x3 = Y(3);

  p = 1.5;
  sigma = 0.6;
  w = 3;
  rho = sqrt((sigma)^2+w^2);

  rdo = [x2;
         -(rho^2)*x1-2*sigma*x2+g(t);
         x1-p*x3];
endfunction

dt = 0.04;
tf = 40.96;
N = 1024;

t = 0:dt:tf;

len_t = length(t);

Y = zeros(3,len_t);

Y(:,1) = [0;0;0];

omega = 0.5;

%APLICAMOS EULER
for i=2:len_t
  Y(:,i) = Y(:,i-1)+dt*f(t(i-1),Y(:,i-1));
endfor

x1 = Y(1,:);
x2 = Y(2,:);
x3 = Y(3,:);

%GRAFICA DE x3(t);
figure(2)
plot(t,x3);

%GRAFICA DE g(t);
figure(1)
plot(t, g(t));

%OBTENEMOS EL VALOR DE LA INTEGRAL Ig CON TRAPRECIOS COMPUESTOS
Ig = (g(t(1)))^2+(g(t(len_t)))^2;

for i=2:(len_t-1)
  Ig += 2*(g(t(i)))^2;
endfor

Ig *= (dt/2);

disp("El valor de Ig es: ");
disp(Ig);

%OBTENEMOS EL VALOR DE LA INTEGRAL I33 CON TRAPECIOS COMPUESTOS
I33 = (x3(1))^2+(x3(len_t))^2;

for i=2:(len_t-1)
  I33 += 2*(x3(i))^2;
endfor

I33 *= (dt/2);

disp("El valor de I33 es: ");
disp(I33);

%CALCULAMOS A Y GRAFICOS y(t)
A = sqrt(Ig/I33);

yt = A*x3;

figure(3)
plot(t,yt);

%BUSCAMOS EL MAXIMO VALOR DE y(t)
max_yt = yt(1);
max_idx = 1;
t_end = round(10/dt)+1;

for i=2:t_end
  if (yt(i)>max_yt)
    max_yt = yt(i);
    max_idx = i;
  endif
endfor

disp("El valor maximo de y(t) es: ");
disp(max_yt);
disp("Le corresponde un valor de abscisa t: ");
disp(t(max_idx));
disp("Esta en la componente numero: ");
disp(max_idx);

Y_rk2 = zeros(3,len_t);
Y_rk2(:,1) = [0;0;0];

%APLICAMOS RK2
for i=2:len_t
  k1 = dt*f(t(i-1), Y_rk2(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = Y_rk2(:,i-1)+k1/(2*omega);
  k2 = dt*f(xg,yg);
  Y_rk2(:,i) = Y_rk2(:,i-1)+(1-omega)*k1+omega*k2;
endfor

x1_rk2 = Y_rk2(1,:);
x2_rk2 = Y_rk2(2,:);
x3_rk2 = Y_rk2(3,:);

%APLICAMOS I33 CON RK2
I33_rk2 = (x3_rk2(1))^2+(x3_rk2(len_t))^2;

for i=2:(len_t-1)
  I33_rk2 += 2*(x3_rk2(i))^2;
endfor

I33_rk2 *= (dt/2);

disp("La I33 rk2 es: ");
disp(I33_rk2);

%MEDIMOS EL ERROR

error = (abs(I33-I33_rk2)/I33_rk2)*100;

disp("El error aproximado es: ");
disp(error);
