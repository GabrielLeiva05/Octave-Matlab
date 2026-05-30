clc, clear;

x = 0:1:3;
y = [1;1;2;4];

phi = phi = [1 0;
       1 1;
       1 2;
       1 3];
phi_trans = transpose(phi);

a = (phi_trans*phi)\(phi_trans*y);

disp(a);

funcion = a(1) + a(2)*x;
plot(x,funcion);
