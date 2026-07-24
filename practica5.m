%PRACTICA INTEGRADOR 5

clc, clear;

function rdo = f(t, Y, delta)
  z1 = Y(1);
  z2 = Y(2);

  T = 15000/13;
  m=0.1;
  p = 10;
  omega1 = 5;

  rdo = [z2;
        (p/m)*sin(omega1*t)-((4*T)/(3*m*delta^2))*z1];

endfunction

function rdo = derivada(delta, vector)
  N = length(vector);
  rdo = zeros(1,N);

  for i=1:N
    if (i==1)
      rdo(i) = (-3*vector(i)+4*vector(i+1)-vector(i+2))/(2*delta);
    elseif (i==N)
      rdo(i) = (3*vector(i)-4*vector(i-1)+vector(i-2))/(2*delta);
    else
      rdo(i) = (vector(i+1)-vector(i-1))/(2*delta);
    endif
  endfor
endfunction

function rdo = int_sc(delta, vector)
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

L = 100;

dr = L/2;

dt = 0.01;
t0=0;
tf=4;

t = t0:dt:tf;

len_t = length(t);

y0 = zeros(2,1);
Y = zeros(2,len_t);
Y(:,1) = y0;

omega = 0.5;

for i=2:len_t
  k1 = dt*f(t(i-1),Y(:,i-1),dr);
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1)+k1/(2*omega);
  k2 = dt*f(xg,yg,dr);
  Y(:,i) = Y(:,i-1)+(1-omega)*k1+omega*k2;
endfor

ul2 = Y(1,:);

figure(1)
plot(t,ul2);

vl2 = derivada(dt, ul2);

figure(2)
plot(ul2,vl2);

%valores ts=1
ts = (1/dt)+1;

u = [(4/3)*ul2(ts);
     ul2(ts);
     0];

disp("Los valores de u son: ");
disp(u);

%Calculo de la integral
r = [0;L/2;L];
e = u.*(2*pi*r);

I = int_sc(dr,e);

disp(["La integral es: ", num2str(I)]);

