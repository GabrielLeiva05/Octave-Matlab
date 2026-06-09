clc, clear;

function rdo = R(t)

  rdo = [10*sin(2*t);
         5*cos(t)];
endfunction

M = [2 0;
     0 1];

C = [0.4 -0.1;
     -0.1 0.3];

K = [6 -2;
     -2 4];

dt = 0.05;
t = 0:dt:4;

N = length(t);

rt = R(t(1));

% calculamos la segunda derivada para luego calcular el u_ant
u0 = [0.5;
      -0.2];

ud0 = [1;
       0.5];

inv_M = inv(M);

udd0 = inv_M*(rt-C*ud0-K*u0);

% calculamos el u_ant
u_ant = u0+dt*ud0+((dt^2)/2)*udd0;

% calculamos G, D y H
G = inv(M+(dt/2)*C);

D = G*(2*M-(dt^2)*K);

H = G*((dt/2)*C - M);

% preparamos la iteracion

u_sig = zeros(2, N);

u_sig(:,1)=u0;

for i=2:N
  b = (dt^2)*G*R(t(i-1));
  u_sig(:,i) = b+D*u_sig(:,i-1)+H*u_ant;
  u_ant = u_sig(:,i-1);
endfor

u1 = u_sig(1,:);
u2 = u_sig(2,:);

figure(2);
plot(t,u1,t,u2);

