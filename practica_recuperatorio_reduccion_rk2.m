clc, clear;

function rdo = f(t, y)

  x = y(1);
  v = y(2);

  rdo = [v;
         cos(0.5*t)-0.4*v-4*x];
endfunction

dt = 0.5;

t = 0:dt:20;

N = length(t);

y = zeros(2, N);

y(:,1) = [0;2];
omega = 0.5;

for i=2:N
  k1 = dt*f(t(i-1), y(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = y(:,i-1)+(1/(2*omega))*k1;
  k2 = dt*f(xg,yg);
  y(:,i) = y(:,i-1)+(1-omega)*k1+omega*k2;
endfor

x = y(1,:);
v = y(2,:);

plot(t,x,t,v);

%Maximo X
[maxX, idxX] = max(x);

disp("El valor mayor de x es: ");
disp(maxX);
disp("En el instante: ");
disp(t(idxX));

%Derivadas numericas
dvdt = zeros(1,N);

for i=1:N
  if (i == 1)
    dvdt(i)=(1/(2*dt)) * (-3*v(i)+4*v(i+1)-v(i+2));
  elseif (i == N)
    dvdt(i)=(1/(2*dt)) * (3*v(i)-4*v(i-1)+v(i-2));
  else
    dvdt(i) = (1/(2*dt)) * (v(i+1)-v(i-1));
  endif
endfor

%Integracion
I = dvdt(N)+dvdt(1);

for i=2:(N-1)
  if (mod(i,2) == 0)
    I += 4* dvdt(i);
  else
    I += 2*dvdt(i);
  endif
endfor

I *= (dt/3);

disp("La integral es: ");
disp(I);

%Error
AX = v(N)-v(1);

error = abs((I-AX)/AX)*100;

disp("El error es:");
disp(error);

