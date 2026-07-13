clc, clear;

function rdo = g(t)
  td = 45;

  if (t>td)
    rdo = 0;
  elseif (t<=td/2)
    rdo = (2*t)/td;
  else
    rdo = 2-(2*t)/td;
  endif
endfunction

K = [2 -1 0 0 0;
     -1 2 -1 0 0;
     0 -1 2 -1 0;
     0 0 -1 2 -1;
     0 0 0 -1 2];

b = (50/19)*[5;8;9;8;5];

M = 5*[1 0 0 0 0;
       0 1 0 0 0;
       0 0 1 0 0;
       0 0 0 1 0;
       0 0 0 0 1];

tf = 150;
dt = 1/10;

t = 0:dt:tf;

N = length(t);

%Construir z0 y dz0. En este ejercicio no se necesita dz0
z0 = [0;0;0;0;0];

%Construimos zdd0 y z_ant
inv_M = inv(M);

zdd0 = inv_M*(b*g(t(1))-K*z0);
z_ant = z0 + ((dt^2)/2)*zdd0;

%Construimos G, D y H
G = inv(M);

D = G*(2*M-(dt^2)*K);

H = G*(-M);

%Preparamos el bucle
z_sig = zeros(5,N);
z_sig(:,1) = z0;

for i=2:N
  f = (dt^2)*G*b*g(t(i-1));
  z_sig(:,i) = f+D*z_sig(:,i-1)+H*z_ant;
  z_ant = z_sig(:,i-1);
endfor

%Graficamos z3
z3 = z_sig(3,:);

figure(1)
plot(t,z3);

%Calculamos la derivada
z3d = zeros(1,N);

for i=1:N
  if (i==1)
    z3d(i) = (-3*z3(i)+4*z3(i+1)-z3(i+2))/(2*dt);
  elseif (i==N)
    z3d(i) = (3*z3(i)-4*z3(i-1)+z3(i-2))/(2*dt);
  else
    z3d(i) = (z3(i+1)-z3(i-1))/(2*dt);
  endif
endfor

%Graficamos z3 como funcion de v3
figure(2)
plot(z3d,z3);

%Calculamos la integral de la derivada
I = z3d(1)+z3d(N);

for i=2:(N-1)
  if (mod(i,2)==0)
    I += 4*z3d(i);
  else
    I += 2*z3d(i);
  endif
endfor

I*= dt/3;

figure(3)
plot(z3d, z3);

%Contamos cuantas veces cambia de signo
cont = 0;
for i=2:N
  if (z3(i-1)*z3(i) < 0)
    cont += 1;
  endif
endfor

disp(cont);
