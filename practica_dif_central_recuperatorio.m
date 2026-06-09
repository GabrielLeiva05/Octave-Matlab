clc, clear;

function rdo = R(t)

  rdo = [5*sin(2*t);
         3*cos(t)];
endfunction

M = [2 0;
     0 1];

C = [0.4 -0.1;
     -0.1 0.4];

K = [6 -2;
     -2 4];

dt =0.05;
t =0:dt:5;

N = length(t);

inv_M = inv(M);

rt = R(t(1));

u0 = [0.5;
      -0.5];

ud0 = [1;
       0];

% calculamos la segunda derivada
udd0 = inv_M*(rt-C*ud0-K*u0);

% calculamos u_ant
u_ant = u0+dt*ud0+((dt^2)/2)*udd0;

% calculamos G, D y H

G = inv(M+(dt/2)*C);

D = G*(2*M-(dt^2)*K);

H = G*((dt/2)*C-M);

% preparamos la iteración

u_sig = zeros(2,N);

u_sig(:,1) = u0;

for i=2:N
  b = (dt^2)*G*R(t(i-1));
  u_sig(:,i) = b+D*u_sig(:,i-1)+H*u_ant;
  u_ant = u_sig(:,i-1);
endfor

u1 = u_sig(1,:);
u2 = u_sig(2,:);

% calculamos la derivada de u1
ud1 = zeros(1,N);

for i=1:N
  if (i==1)
    ud1(i) = (1/(2*dt))*(-3*u1(i)+4*u1(i+1)-u1(i+2));
  elseif (i == N)
    ud1(i) = (1/(2*dt))*(3*u1(i)-4*u1(i-1)+u1(i-2));
  else
    ud1(i) = (1/(2*dt))*(u1(i+1)-u1(i-1));
  endif
endfor

plot(t,u1,t,u2, t, ud1);

% calculamos el maximo de la derivada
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
disp(t(max_idx));

% calculamos la integral de ud1
I = ud1(1)+ud1(N);

for i=2:(N-1)
  if (mod(i,2) == 0)
    I += 4*ud1(i);
  else
    I += 2*ud1(i);
  endif
endfor

I *= (dt/3);

disp(I);

% calculamos el error

AT = u1(N)-u1(1);

error = abs((I-AT)/AT)*100;

disp(error);


