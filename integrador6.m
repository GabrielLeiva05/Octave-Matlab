%EJERCICIO INTEGRADOR 6

clc, clear;

function rdo = g(t)
  w = [0.3 0.6 10 15];
  c = [15 -15 -5 5];

  rdo = 0;

  for k=1:4
    rdo += c(k)*sin(w(k)*t);
  endfor
endfunction

function rdo = f(t, Y)
  x1 = Y(1);
  x2 = Y(2);
  x3 = Y(3);

  sigma = 0.6;
  p = 1.5;
  w = 3;
  rho = sqrt(sigma^2+w^2);

  rdo = [x2;
         -(rho^2)*x1-2*sigma*x2+g(t);
         x1-p*x3];

endfunction

function rdo = integral_sc(delta, vector)
  N = length(vector);
  rdo = vector(1)+vector(end);

  for i=2:N-1
    if (mod(i,2)==0)
      rdo += 4*vector(i);
    else
      rdo += 2*vector(i);
    endif
  endfor
  rdo *= delta/3;
endfunction

dt = 0.04;
tf = 40.96;

t = 0:dt:tf;

len_t = length(t);

Y = zeros(3,len_t);
Y(:,1) = [0;0;0];

for i=2:len_t
  Y(:,i) = Y(:,i-1)+dt*f(t(i-1),Y(:,i-1));
endfor

x3_euler = Y(3,:);

%Graficamos x3 obtenida con euler sobre todo t
figure(1)
plot(t,x3_euler);

%Graficamos la funcion g(t)
gt = g(t);

figure(2)
plot(t,gt);

%Calculamos la integral Ig
gt2 = gt.^2;

Ig = integral_sc(dt,gt2);

disp("La integral Ig es: ");
disp(Ig);

%Calculamos la integral I33
x3_euler2 = x3_euler.^2;

I33 = integral_sc(dt,x3_euler2);

disp("La integral I33 es: ");
disp(I33);

%Obtenemos y graficamos y(t)
A = sqrt(Ig/I33);

yt = A*x3_euler;

figure(3)
plot(t,yt);

%Buscamos el valor maximo positivo de yt
idx_max = 1;
val_max = yt(1);
lim_max = (10/dt)+1;

for i=2:lim_max
  if (yt(i)>val_max)
    val_max = yt(i);
    idx_max = i;
  endif
endfor

disp("El valor maximo positivo es: ");
disp(val_max);
disp("Le corresponde un valor de abscisa t igual a: ");
disp(t(idx_max));
disp("Que está en la componente: ");
disp(idx_max);

Y_rk2 = zeros(3,len_t);
Y_rk2(:,1) = [0;0;0];
omega_rk2 = 0.5;

for i=2:len_t
  k1 = dt*f(t(i-1),Y_rk2(:,i-1));
  xg = t(i-1)+dt/(2*omega_rk2);
  yg = Y_rk2(:,i-1)+k1/(2*omega_rk2);
  k2 = dt*f(xg,yg);
  Y_rk2(:,i) = Y_rk2(:,i-1)+(1-omega_rk2)*k1+omega_rk2*k2;
endfor

x3_rk2 = Y_rk2(3,:);

x32_rk2 = x3_rk2.^2;

I33_rk2 = integral_sc(dt,x32_rk2);

disp("El valor de I33 con rk2 es: ");
disp(I33_rk2);

%Calculo de error
error = 100 * (abs(I33-I33_rk2))/I33_rk2;

disp("El error global es:");
disp(error);
