clc, clear;

function rdo = f(t, Y);

  M = [1 0;
       0 2];

  C = [0.2 0;
       0 0.5];

  K = [5 -2;
       -2 3];

  R = [sin(t);
       2*cos(t)];

  u = Y(1:2);

  w = Y(3:4);  % w = u' -> w' = u''

  inv_M = inv(M);

  rdo = [w;
         inv_M*(R-C*w-K*u)];
endfunction

dt = 0.05;
t = 0:dt:5;

N = length(t);

Y = zeros(4,N);

Y(:,1) = [1;
          0;
          0;
          1];

omega = 0.5;

for i=2:N
  k1 = dt * f(t(i-1), Y(:,i-1));
  xg = t(i-1)+dt/(2*omega);
  yg = Y(:,i-1)+k1/(2*omega);
  k2 = dt*f(xg,yg);
  Y(:,i) = Y(:,i-1)+(1-omega)*k1+omega*k2;
endfor

u1 = Y(1,:);
u2 = Y(2,:);

plot(t,u1,t,u2);

% calculo de derivada de u1

ud1 = zeros(1,N);

for i=1:N
  if (i==1)
    ud1(i)=(1/(2*dt))*(-3*u1(i)+4*u1(i+1)-u1(i+2));
  elseif (i == N)
    ud1(i)=(1/(2*dt))*(3*u1(i)-4*u1(i-1)+u1(i-2));
  else
    ud1(i) = (1/(2*dt))* (u1(i+1)-u1(i-1));
  endif
endfor

plot(t,u1,t,u2,t,ud1);

% calculo de derivada de u3,u4 como vector
u3_u4 = Y(3:4,:);

du3_du4 = zeros(2,N);

for i=1:N
  if (i == 1)
    du3_du4(:,i) = (1/(2*dt))*(-3*u3_u4(:,i)+4*u3_u4(:,i+1)-u3_u4(i+2));
  elseif (i == N)
    du3_du4(:,i) = (1/(2*dt))*(3*u3_u4(:,i)-4*u3_u4(:,i-1)+u3_u4(:,i-2));
  else
    du3_du4(:,i) = (1/(2*dt))*(u3_u4(i+1)-u3_u4(i-1));
  endif
endfor

% obtener el maximo de ud1

max_ud1 = ud1(1);
max_idx = 1;

for i=2:N
  if (ud1(i)>max_ud1)
    max_ud1 = ud1(i);
    max_idx = i;
  endif
endfor

disp(max_ud1);
disp(max_idx);

% obtener la integral de u1

I = u1(1)+u1(N);

for i=2:(N-1)
  if (mod(i,2)==0)
    I += 4*u1(i);
  else
    I += 2*u1(i);
  endif
endfor

I *= (dt/3);

disp(I);

% calculo el error
AT = u1(N)-u1(1);

error = abs((I-AT)/AT)*100;

disp(error);



