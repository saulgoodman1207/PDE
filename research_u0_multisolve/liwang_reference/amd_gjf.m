clc
clear
format long
n=36;
lemda0=10*pi^2;
mu=0;
ab=r_jacobi(n+1,0,0); %求勒让德多项式的值
zd=gauss(n+1,ab); %求高斯点的值
rtx=0.5*(zd(:,1)+1);  %求勒让德点的值原来在-1~1上平移到0~1上
wtx=0.5*zd(:,2);  %权值
le=[];   %求基函数
le(1,:)=ones(n+1,1);
le(2,:)=2*rtx-1;
p=3;
for j=3:n+1
   le(j,:)=((2*(j-1)-1)*le(2,:).*le(j-1,:)-(j-2)*le(j-2,:))/(j-1);
end
  for j=1:n-1
     psi(j,:)=(le(j,:)-le(j+2,:))/sqrt(4*(j-1)+6);
  end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求特征向量
A1=sin(pi*rtx);A2=sin(3*pi*rtx);
fi=sqrt(2)/2*(A1*A2'+A2*A1'); clear  A1 A2
w=zeros(n-1);
A=2*eye(n-1);  %%%求矩阵
for i=1:n-1
    B(i,i)=1/(4*(i-1)+6)*(1/(2*(i-1)+1)+1/(2*(i-1)+5));
    if i<n-2
    B(i,i+2)=-1/(sqrt(4*(i+1)+6)*sqrt(4*(i-1)+6)*(2*(i+1)+1));
    B(i+2,i)=B(i,i+2);
    end
end

for tau=0.1:0.2:4.5
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%求第一非线性项，里面高斯数值求积
u=zeros(n+1);
     for k=1:n+1
        for m=1:n+1
            for l=1:n-1
                for t=1:n-1
                    u(k,m)=u(k,m)+w(l,t)*psi(l,k)*psi(t,m);   
                end
            end
        end  
     end
A2=zeros(n-1);
A3=zeros(n-1);
A4=zeros(n-1);
for i=1:n-1
    for j=1:n-1
     for k=1:n+1
        for m=1:n+1
 A2(i,j)=A2(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
 A3(i,j)=A3(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*(tau*fi(k,m)+u(k,m))^p;  
        end
     end
    end
end
A4=tau*A2;A2=mu*tau*A2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求非线性项的jacobia
fja=zeros((n-1)^2);
for l=1:n-1
    for t=1:n-1
        for i=1:n-1
            for j=1:n-1
                for k=1:n+1
                    for m=1:n+1
                        fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*((p*(tau*fi(k,m)+u(k,m))^(p-1))*psi(l,k)*psi(t,m));
                    end
                end
            end
        end
    end
end

s1=0;
for i=1:n+1
    for j=1:n+1
      s1=s1+wtx(i)*wtx(j)*u(i,j)*fi(i,j);
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%总的F表达式
F=zeros((n-1)^2+1,1);
X=zeros((n-1)^2+1,1);
x=zeros((n-1)^2,1);
f_1=zeros((n-1)^2,1);
f_2=zeros((n-1)^2,1);
for i=1:(n-1)
        for  j=1:(n-1)
            x((n-1)*(i-1)+j)=w(i,j);
            f_1((n-1)*(i-1)+j)=A2(i,j);
            f_2((n-1)*(i-1)+j)=A3(i,j);
         end
end
F=[-(kron(A,B)+kron(B,A))*x+(mu+lemda0)*kron(B,B)*x+f_1+f_2;s1];
X(1:(n-1)^2,1)=x;
X((n-1)^2+1,1)=mu;
%%%%%%%%%%%%%%%%%%%%%%%%总的jacobia
Fja=zeros((n-1)^2+1);
F_mu=zeros((n-1)^2,1);
F_w=zeros(1,(n-1)^2+1);
%%%%%%%%%%%%%%%%%%%%%%%%先求正交项的jacobia
for i=1:n-1
    for j=1:n-1
     F_w((n-1)*(i-1)+j)=0;
     for k=1:n+1
        for m=1:n+1
            F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
        end
     end
   end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  for i=1:(n-1)
        for j=1:(n-1)
            F_mu((n-1)*(i-1)+j)=A4(i,j);
        end
  end
F_mu=F_mu+kron(B,B)*x; 
Fja=[-(kron(A,B)+kron(B,A))+(mu+lemda0)*kron(B,B)+fja,F_mu;F_w];
Fja=sparse(Fja);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % 以下做循环迭代次数
  X0=X+2e-4;
    k1=0;
    while norm(X-X0)>1e-8
        k1=k1+1;
        X0=X;
        X=X0-Fja\F;
        if k1>30,error('solve x has too many iterates!');end 
  for i=1:(n-1)
            for j=1:(n-1)
                w(i,j)=X((n-1)*(i-1)+j);
            end
  end
        mu=X((n-1)^2+1);
%%%%%%%%%%%%%%%%%%%求第一非线性项，里面高斯数值求积
A2=zeros(n-1);
A4=zeros(n-1);
for i=1:n-1
    for j=1:n-1
     A2(i,j)=0;
     A4(i,j)=0;
     for k=1:n+1
        for m=1:n+1
            A2(i,j)=A2(i,j)+mu*tau*wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
            A4(i,j)=A4(i,j)+tau*wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
        end
     end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
u=zeros(n+1);
     for k=1:n+1
        for m=1:n+1
            u(k,m)=0;
            for l=1:n-1
                for t=1:n-1
                    u(k,m)=u(k,m)+w(l,t)*psi(l,k)*psi(t,m);   
                end
            end
        end
     end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求后面两非线性项
A3=zeros(n-1);
for i=1:n-1
  for j=1:n-1
     A3(i,j)=0;
     for k=1:n+1
        for m=1:n+1
%             u(k,m)=0;
%             for l=1:n-1
%                 for t=1:n-1
%                     u(k,m)=u(k,m)+w(l,t)*psi(l,k)*psi(t,m);
%                 end         
%             end
            A3(i,j)=A3(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*((tau*fi(k,m)+u(k,m))^p);  
         end
     end
 end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求非线性项的jacobia
fja=zeros((n-1)^2);
for l=1:n-1
  for t=1: n-1
   for i=1:n-1
        for j=1: n-1
    fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)=0;
         for k=1:n+1
            for m=1:n+1
        fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*((p*(tau*fi(k,m)+u(k,m))^(p-1))*psi(l,k)*psi(t,m));  
            end
         end
        end
    end
  end
end

s1=0;
for i=1:n+1
    for j=1:n+1
      s1=s1+wtx(i)*wtx(j)*u(i,j)*fi(i,j);
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%总的F表达式
F=zeros((n-1)^2+1,1);
X=zeros((n-1)^2+1,1);
x=zeros((n-1)^2,1);
f_1=zeros((n-1)^2,1);
f_2=zeros((n-1)^2,1);
for i=1:(n-1)
        for  j=1:(n-1)
            x((n-1)*(i-1)+j)=w(i,j);
            f_1((n-1)*(i-1)+j)=A2(i,j);
            f_2((n-1)*(i-1)+j)=A3(i,j);
         end
end
F=[-(kron(A,B)+kron(B,A))*x+(mu+lemda0)*kron(B,B)*x+f_1+f_2;s1];
X(1:(n-1)^2,1)=x;
X((n-1)^2+1,1)=mu;
%%%%%%%%%%%%%%%%%%%%%%%%总的jacobia
Fja=zeros((n-1)^2+1);
F_mu=zeros((n-1)^2,1);
F_w=zeros(1,(n-1)^2+1);
%%%%%%%%%%%%%%%%%%%%%%%%先求正交项的jacobia
for i=1:n-1
    for j=1:n-1
     F_w((n-1)*(i-1)+j)=0;
     for k=1:n+1
        for m=1:n+1
            F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
        end
     end
   end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  for i=1:(n-1)
        for j=1:(n-1)
            F_mu((n-1)*(i-1)+j)=A4(i,j);
        end
  end
F_mu=F_mu+kron(B,B)*x; 
Fja=[-(kron(A,B)+kron(B,A))+(mu+lemda0)*kron(B,B)+fja,F_mu;F_w];
Fja=sparse(Fja);
 end
mu
k1
end
mu0=mu;
%%%%%%下面相当于交换参数
    for   mu=mu0:(-lemda0-mu0)/40:-lemda0 
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
  u=zeros(n+1);
     for k=1:n+1
        for m=1:n+1
            for l=1:n-1
                for t=1:n-1
                    u(k,m)=u(k,m)+w(l,t)*psi(l,k)*psi(t,m);   
                end
            end
        end  
     end
A2=zeros(n-1);
A3=zeros(n-1);
A4=zeros(n-1);
A5=zeros(n-1);
for i=1:n-1
    for j=1:n-1
     for k=1:n+1
        for m=1:n+1
 A2(i,j)=A2(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
 A3(i,j)=A3(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*(tau*fi(k,m)+u(k,m))^p;
 A5(i,j)=A5(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*p*(tau*fi(k,m)+u(k,m))^(p-1)*fi(k,m);
        end
     end
    end
end
A4=mu*A2;A2=mu*tau*A2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求非线性项的jacobia
fja=zeros((n-1)^2);
for l=1:n-1
    for t=1:n-1
        for i=1:n-1
            for j=1:n-1
                for k=1:n+1
                    for m=1:n+1
                        fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*((p*(tau*fi(k,m)+u(k,m))^(p-1))*psi(l,k)*psi(t,m));
                    end
                end
            end
        end
    end
end
s1=0;
for i=1:n+1
    for j=1:n+1
      s1=s1+wtx(i)*wtx(j)*u(i,j)*fi(i,j);
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%总的F表达式
F=zeros((n-1)^2+1,1);
X=zeros((n-1)^2+1,1);
x=zeros((n-1)^2,1);
f_1=zeros((n-1)^2,1);
f_2=zeros((n-1)^2,1);
f_3=zeros((n-1)^2,1);
for i=1:(n-1)
        for  j=1:(n-1)
            x((n-1)*(i-1)+j)=w(i,j);
            f_1((n-1)*(i-1)+j)=A2(i,j);
            f_2((n-1)*(i-1)+j)=A3(i,j);
            f_3((n-1)*(i-1)+j)=A5(i,j);  
         end
end
F=[-(kron(A,B)+kron(B,A))*x+(mu+lemda0)*kron(B,B)*x+f_1+f_2;s1];
X(1:(n-1)^2,1)=x;
X((n-1)^2+1,1)=tau;
%%%%%%%%%%%%%%%%%%%%%%%%总的jacobia
Fja=zeros((n-1)^2+1);
F_tau=zeros((n-1)^2,1);
F_w=zeros(1,(n-1)^2+1);
%%%%%%%%%%%%%%%%%%%%%%%%先求正交项的jacobia
for i=1:n-1
    for j=1:n-1
     F_w((n-1)*(i-1)+j)=0;
     for k=1:n+1
        for m=1:n+1
            F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
        end
     end
    end                                             
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  for i=1:(n-1)
        for j=1:(n-1)
            F_tau((n-1)*(i-1)+j)=A4(i,j);
        end
  end
F_tau=F_tau+f_3; 
Fja=[-(kron(A,B)+kron(B,A))+(mu+lemda0)*kron(B,B)+fja,F_tau;F_w];
Fja=sparse(Fja);
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % 以下做循环迭代次数
  X0=X+2e-4;
    k1=0;
    while norm(X-X0)>1e-8
        k1=k1+1;
        X0=X;
        X=X0-Fja\F;
        if k1>30,error('solve x has too many iterates!');end 
  for i=1:(n-1)
            for j=1:(n-1)
                w(i,j)=X((n-1)*(i-1)+j);
            end
  end
        tau=X((n-1)^2+1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求后面两非线性项
 u=zeros(n+1);
     for k=1:n+1
        for m=1:n+1
            for l=1:n-1
                for t=1:n-1
                    u(k,m)=u(k,m)+w(l,t)*psi(l,k)*psi(t,m);   
                end
            end
        end  
     end
A2=zeros(n-1);
A3=zeros(n-1);
A4=zeros(n-1);
A5=zeros(n-1);
for i=1:n-1
    for j=1:n-1
     for k=1:n+1
        for m=1:n+1
 A2(i,j)=A2(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
 A3(i,j)=A3(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*(tau*fi(k,m)+u(k,m))^p;
 A5(i,j)=A5(i,j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*p*(tau*fi(k,m)+u(k,m))^(p-1)*fi(k,m);
        end
     end
    end
end
A4=mu*A2;A2=mu*tau*A2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求非线性项的jacobia
fja=zeros((n-1)^2);
for l=1:n-1
    for t=1:n-1
        for i=1:n-1
            for j=1:n-1
                for k=1:n+1
                    for m=1:n+1
                        fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja((n-1)*(l-1)+t,(n-1)*(i-1)+j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*((p*(tau*fi(k,m)+u(k,m))^(p-1))*psi(l,k)*psi(t,m));
                    end
                end
            end
        end
    end
end
s1=0;
for i=1:n+1
    for j=1:n+1
      s1=s1+wtx(i)*wtx(j)*u(i,j)*fi(i,j);
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%总的F表达式
F=zeros((n-1)^2+1,1);
X=zeros((n-1)^2+1,1);
x=zeros((n-1)^2,1);
f_1=zeros((n-1)^2,1);
f_2=zeros((n-1)^2,1);
f_3=zeros((n-1)^2,1);
for i=1:(n-1)
        for  j=1:(n-1)
            x((n-1)*(i-1)+j)=w(i,j);
            f_1((n-1)*(i-1)+j)=A2(i,j);
            f_2((n-1)*(i-1)+j)=A3(i,j);
            f_3((n-1)*(i-1)+j)=A5(i,j);  
         end
end
F=[-(kron(A,B)+kron(B,A))*x+(mu+lemda0)*kron(B,B)*x+f_1+f_2;s1];
X(1:(n-1)^2,1)=x;
X((n-1)^2+1,1)=tau;
%%%%%%%%%%%%%%%%%%%%%%%%总的jacobia
Fja=zeros((n-1)^2+1);
F_tau=zeros((n-1)^2,1);
F_w=zeros(1,(n-1)^2+1);
%%%%%%%%%%%%%%%%%%%%%%%%先求正交项的jacobia
for i=1:n-1
    for j=1:n-1
     F_w((n-1)*(i-1)+j)=0;
     for k=1:n+1
        for m=1:n+1
            F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wtx(k)*wtx(m)*psi(i,k)*psi(j,m)*fi(k,m);
        end
     end
    end                                             
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  for i=1:(n-1)
        for j=1:(n-1)
            F_tau((n-1)*(i-1)+j)=A4(i,j);
        end
  end
F_tau=F_tau+f_3; 
Fja=[-(kron(A,B)+kron(B,A))+(mu+lemda0)*kron(B,B)+fja,F_tau;F_w];
Fja=sparse(Fja);  
end
 -lemda0-mu
 k1
   end
 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
u=zeros(n+1);
      for k=1:n+1
         for m=1:n+1
             u(k,m)=0;
             for l=1:n-1
                 for t=1:n-1
                     u(k,m)=u(k,m)+w(l,t)*psi(l,k)*psi(t,m);   
                 end
             end
         end
      end
  u=tau*fi+u; 
v=[zeros(1,n+3);zeros((n+1),1),u,zeros((n+1),1);zeros(1,n+3)];
a=[0;rtx;1];
b=[0;rtx;1]; 
a1=0:0.025:1;
b1=[0:0.025:1]';
z1=interp2(a,b,v,a1,b1,'spline');
mesh(a1,b1,z1)
%  AXIS([0 1 0 1 0 8])
grid off

% meshc(a1,b1,z)
% xlabel('x')
% ylabel('y')
% zlabel('u(x,y)')
% view(3)
% grid on
% %  AXIS([0 1 0 1 0 12])