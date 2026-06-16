%MODELO PRACTICA FINAL - M2
clc,clear;

function rdo = f(t, Y)
  A = 5;
  B = 2;
  C = 12;
  D = 15;

  w = Y(1);
  wd = Y(2);

  rdo = [wd;
        (D*t*sin(3*t)-C*w-B*wd)/A];
endfunction

dt = 0.02;
t = 0:dt:6;

N = length(t);

Y = zeros(2,N);
Y(:,1) = [5;2];

omega = 0.5;

%APLICAMOS RK2
for i=2:N
  k1 = dt*f(t(i-1),Y(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1)+k1/(2*omega);
  k2 = dt*f(xg,yg);
  Y(:,i) = Y(:,i-1)+(1-omega)*k1+omega*k2;
endfor

w = Y(1,:);
wd = Y(2,:);

%GRAFICAMOS W
figure(1)
plot(w,wd);

%CALCULAMOS LA DERIVADA NUMERICA DE W
der_w = zeros(1,N);

for i=1:N
  if (i == 1)
    der_w(i) = (1/(2*dt))*(-3*w(i)+4*w(i+1)-w(i+2));
  elseif (i == N)
    der_w(i) = (1/(2*dt))*(3*w(i)-4*w(i-1)+w(i-2));
  else
    der_w(i) = (1/(2*dt))*(w(i+1)-w(i-1));
  endif
endfor

%CALCULO DE LA INTEGRAL DE W
limite_for = round(4/dt)+1;
inicio_for = round(1/dt)+1;

I = (5+w(inicio_for))*t(inicio_for)^2+(5+w(limite_for))*t(limite_for)^2;

for i=(inicio_for+1):(limite_for-1)
  if (mod(i,2) == 0)
    I += 4*(5+w(i))*t(i)^2;
  else
    I += 2*(5+w(i))*t(i)^2;
  endif
endfor
I *= (dt/3);

disp("El valor de la integral I es: ");
disp(I);

%GRAFICAMOS LA INTEGRAL RESPECTO A T
figure(2)
plot(t(inicio_for:limite_for), (5+w(inicio_for:limite_for)).*t(inicio_for:limite_for).^2);
