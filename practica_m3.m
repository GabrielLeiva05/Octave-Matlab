%MODELO PRACTICA FINAL - M3

clc, clear;

function rdo = g(t)
  td = 45;

  if (t>td)
    rdo = 0;
  elseif (t<=td/2)
    rdo = (2*t)/td;
  else
    rdo = 2 -(2*t)/td;
  endif
endfunction

K = [2 -1 0 0 0;
       -1 2 -1 0 0;
       0 -1 2 -1 0;
       0 0 -1 2 -1;
       0 0 0 -1 2];

b = (50/19)*[5;8;9;8;5];

M = [5 0 0 0 0;
       0 5 0 0 0;
       0 0 5 0 0;
       0 0 0 5 0;
       0 0 0 0 5];

inv_M = inv(M);

tf = 150;
Dt = 1/10;

t = 0:Dt:tf;

N = length(t);

%Construimos z y zdd
u0 = [0;0;0;0;0];
%ud0 = [0;0;0;0;0];

udd0 = inv_M*(b*g(t(1))-K*u0);
u_ant = u0 +((Dt^2)/2)*udd0;

%CONSTRUIMOS G, D Y H

G = inv(M);

D = G*(2*M-(Dt^2)*K);

H = -(G*M);

%PREPARAMOS EL BUCLE

u_sig = zeros(5,N);

u_sig(:,1) = u0;

for i=2:N
  f = (Dt^2)*G*b*g(t(i-1));
  u_sig(:,i) = f+D*u_sig(:,i-1)+H*u_ant;
  u_ant = u_sig(:,i-1);
endfor

u3 = u_sig(3,:);

%Graficamos u3
figure(1)
plot(t,u3);

%Calculamos la derivada de u3
u3dd = 0;

for i=1:N
  if (i == 1)
    u3dd(i) = (1/(2*Dt))*(-3*u3(i)+4*u3(i+1)-u3(i+2));
  elseif (i == N)
    u3dd(i) = (1/(2*Dt))*(3*u3(i)-4*u3(i-1)+u3(i-2));
  else
    u3dd(i) = (1/(2*Dt))*(u3(i+1)-u3(i-1));
  endif
endfor

%Graficamos la derivada u3
figure(2)
plot(t,u3dd);

%Calculamos la integral de la derivada
I = u3dd(1)+u3dd(N);

for i=2:(N-1)
  if (mod(i,2)==0)
    I += 4*u3dd(i);
  else
    I += 2*u3dd(i);
  endif
endfor

I *= (Dt/3);

disp("La integral es: ");
disp(I);

%La integral de u3dd es u3
figure(3)
plot(u3dd, u3);

%CONTEO DE CAMBIO DE SIGNO
%positivo * negativo < 0

cont = 0;

for i=2:N
  if (u3(i-1)*u3(i)<0)
    cont += 1;
  endif
endfor

disp("La cantidad de veces que se cambia el signo son: ");
disp(cont);
