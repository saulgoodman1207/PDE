%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%下面程序是画图用的 ！
rtx=(rtx+1)/2;
a1=0:0.01:1;
b1=[0:0.01:2*pi]';
z1=interp2(rtx,rty,fi,a1,b1,'spline');
x1=cos(b1)*a1;
y1=sin(b1)*a1;
mesh(x1,y1,z1);
% cs=contour(x1,y1,z1,50)
% clabel(cs)
% colorbar
view(3)
%  AXIS([-1 1 -1 1 0 14])