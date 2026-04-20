%数值计算p＝3时的圆区域上emden方程的解
clc
clear
format long
n=20;
m=30;
mu=0;
ab=r_jacobi(n+1,0,0); %求勒让德多项式的值
zd=gauss(n+1,ab); %求高斯点的值
rtx=zd(:,1);  %求勒让德点的值
for i=1:4*m+1  %求数值积分点的值
rty(i,1)=2*pi*(i-1)/(4*m+1);
end 
wtx=zd(:,2);  %权值
wty=2*pi/(4*m+1);
le=[];   %求基函数
le(1,:)=ones(n+1,1);
le(2,:)=rtx;
for j=3:n+1
  le(j,:)=((2*(j-1)-1)*le(2,:).*le(j-1,:)-(j-2)*le(j-2,:))/(j-1);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% m=0时的情况
 for j=1:n-1                
     psi1(j,:)=(le(j,:)-le(j+1,:));
 end
 A1=zeros(n-1);C1=zeros(n-1);
for i=1:n-1
    A1(i,i)=2*(i-1)+2;
end
 for i=1:n-1
      C1(i,i)=4*i/((2*(i-1)+1)*(2*(i-1)+3));
    if i<n-1
    C1(i,i+1)=4/((2*(i-1)+1)*(2*(i-1)+3)*(2*(i-1)+5));
    C1(i+1,i)=C1(i,i+1);
    end
    if i<n-2
    C1(i,i+2)=-2*(i+1)/((2*(i-1)+3)*(2*(i-1)+5));
    C1(i+2,i)=C1(i,i+2);
    end
 end
  
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% m不等于0时的情况
 for j=1:n-1
     psi(j,:)=(le(j,:)-le(j+2,:));
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%　求每一个小方程的矩阵  
A=zeros(n-1);B=zeros(n-1);C=zeros(n-1);
for i=1:n-1
    A(i,i)=4*(i-1)+6;
    if i<n-1
    A(i,i+1)=2*(i-1)+4;
    A(i+1,i)=A(i,i+1);
    end
end
 for i=1:n-1
      B(i,i)=2*(2*(i-1)+3)/(i*(i+1));
    if i<n-1
    B(i,i+1)=-2/(i+1);
    B(i+1,i)=B(i,i+1);
     end
 end
 for i=1:n-1
      C(i,i)=2/(2*(i-1)+1)+2/(2*(i-1)+5);
    if i<n-1
    C(i,i+1)=2/((2*(i-1)+1)*(2*(i-1)+5))+2*(i+2)/((2*(i-1)+5)*(2*(i-1)+7));
    C(i+1,i)=C(i,i+1);
    end
    if i<n-2
    C(i,i+2)=-2/(2*(i-1)+5);
    C(i+2,i)=C(i,i+2);
    end
    if i<n-3
    C(i,i+3)=-2*(i+2)/((2*(i-1)+5)*(2*(i-1)+7));
    C(i+3,i)=C(i,i+3);
    end
 end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 求线性项第一和二项的系数矩阵
for i=1:2*m+1
    AA(:,:,i)=zeros((n-1),(2*m+1)*(n-1));
end
 for i=1:m
    AA(:,:,i)=[zeros(n-1,(i-1)*(n-1)) A zeros(n-1,(2*m+1-i)*(n-1))];  
 end
AA(:,:,m+1)=[zeros(n-1,m*(n-1)) A1 zeros(n-1,m*(n-1))]; 
  for i=m+2:2*m+1
    AA(:,:,i)=[zeros(n-1,(i-1)*(n-1)) A zeros(n-1,(2*m+1-i)*(n-1))];  
 end
 fj1=[];
for i=1:2*m+1
    fj1=[fj1;AA(:,:,i)];  
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:2*m+1
    BB(:,:,i)=zeros((n-1),(2*m+1)*(n-1));
end
 for i=1:m
    BB(:,:,i)=[zeros(n-1,(i-1)*(n-1)) i^2*B zeros(n-1,(2*m+1-i)*(n-1))];  
 end
for i=m+2:2*m+1
    BB(:,:,i)=[zeros(n-1,(i-1)*(n-1)) (i-m-1)^2*B  zeros(n-1,(2*m+1-i)*(n-1))];  
 end 
 fj2=[];
for i=1:2*m+1
    fj2=[fj2;BB(:,:,i)];  
end  
fja=fj1+fj2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 求线性项第三项的系数矩阵
for i=1:2*m+1
    CC(:,:,i)=zeros((n-1),(2*m+1)*(n-1));
end
 for i=1:m
    CC(:,:,i)=[zeros(n-1,(i-1)*(n-1)) C zeros(n-1,(2*m+1-i)*(n-1))];  
 end
CC(:,:,m+1)=[zeros(n-1,m*(n-1)) C1 zeros(n-1,m*(n-1))]; 
  for i=m+2:2*m+1
    CC(:,:,i)=[zeros(n-1,(i-1)*(n-1)) C zeros(n-1,(2*m+1-i)*(n-1))];  
 end
 fj3=[];
for i=1:2*m+1
    fj3=[fj3;CC(:,:,i)];  
end
a=zeros(m,n-1);
b=zeros(m+1,n-1);
fja1=inv(fj3/4)*fja;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 求特征值和特征向量
 d=eig(fja1);
 %第1
 [ap,p]=min(abs(d));
% % 第2
       d(p)=d(p)+10000;
     [ap,p]=min(abs(d));
% % %   % 第3
      d(p)=d(p)+10000;
     [ap,p]=min(abs(d));
% % %    % 第4
      d(p)=d(p)+10000;
     [ap,p]=min(abs(d));
% % % %   % 第5  
       d(p)=d(p)+10000;
      [ap,p]=min(abs(d));
% %    % 第6  0.1:0.5:5.6 n=5,m=6
     d(p)=d(p)+10000;
     [ap,p]=min(abs(d));
% %    % 第7
    d(p)=d(p)+10000;
    [ap,p]=min(abs(d));
%    % 第8
    d(p)=d(p)+10000;
    [ap,p]=min(abs(d));
   % 第9
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
   % 第10
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
   % 第11
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
    % 第12
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
    % 第13
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
    % 第14
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
   % 第15
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
   % 第16
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
    % 第17
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
    % 第18
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
   % 第19
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
%    % 第20  lemda0= 98.726272477249438,tau=0.1:0.5:6.1
    d(p)=d(p)+10000;
    [ap,p]=min(abs(d));
    % 第21
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
    % 第22
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
    % 第23
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
    % 第24
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
     % 第25 lemda0=1.224277960649287e+002,tau=0.1:0.5:6.1
   d(p)=d(p)+10000;
   [ap,p]=min(abs(d));
%    % 第26
%    d(p)=d(p)+10000;
%    [ap,p]=min(abs(d));
%    % 第27
%    d(p)=d(p)+10000;
%    [ap,p]=min(abs(d));
%    % 第28
%    d(p)=d(p)+10000;
%    [ap,p]=min(abs(d));
%    % 第29
%    d(p)=d(p)+10000;
%    [ap,p]=min(abs(d));
 %%%%%%%%%%%%%%%%%
 lemda0=d(p)
 [v,d]=eig(fja1);
 Fi=v(:,p);
  for i=1:m
          for  j=1:n-1
              Fi1(i,j)=Fi((n-1)*(i-1)+j);
          end
  end 
  for i=m+1:2*m+1
          for  j=1:n-1
              Fi2(i-m,j)=Fi((n-1)*(i-1)+j);
          end
  end
  fi1=zeros(4*m+1,n+1);
      for k=1:4*m+1
         for j=1:n+1
             for l=1:m
                 for t=1:n-1
                     fi1(k,j)=fi1(k,j)+Fi1(l,t)*sin(l*rty(k))*psi(t,j);   
                 end
             end
         end  
      end
fi2=zeros(4*m+1,n+1); 
    for k=1:4*m+1
         for j=1:n+1
             for l=1
                 for t=1:n-1
                     fi2(k,j)=fi2(k,j)+Fi2(l,t)*cos((l-1)*rty(k))*psi1(t,j);   
                 end
             end
             for l=2:m+1
                 for t=1:n-1
                     fi2(k,j)=fi2(k,j)+Fi2(l,t)*cos((l-1)*rty(k))*psi(t,j);   
                 end
             end
         end  
    end
      fi=fi1+fi2;
      clear fja1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%表示特征向量　
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for tau=0.1:0.5:6.1   %4.3趋向于0,   5.1太大, 4.4太大  

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%求第一非线性项，里面高斯数值求积
 u1=zeros(4*m+1,n+1);
      for k=1:4*m+1
         for j=1:n+1
             for l=1:m
                 for t=1:n-1
                     u1(k,j)=u1(k,j)+a(l,t)*sin(l*rty(k))*psi(t,j);   
                 end
             end
         end  
      end
u2=zeros(4*m+1,n+1); 
    for k=1:4*m+1
         for j=1:n+1
             for l=1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi1(t,j);   
                 end
             end
             for l=2:m+1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi(t,j);   
                 end
             end
         end  
    end
u=u1+u2;
 A2=zeros(2*m+1,n-1);
 A3=zeros(2*m+1,n-1);
 A4=zeros(2*m+1,n-1);
 for i=1:m
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*(tau*fi(k,t)+u(k,t))^3;  
         end
      end
     end
 end
 for i=m+1   %%%m=0 的情况 ！！
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*(tau*fi(k,t)+u(k,t))^3;  
         end
      end
     end
 end
 for i=m+2:2*m+1
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*(tau*fi(k,t)+u(k,t))^3;  
         end
      end
     end
 end
   A4=tau*A2;A2=mu*tau*A2;
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求非线性项的jacobia
 fja1=zeros((2*m+1)*(n-1));
 for l=1:m
     for t=1:n-1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*(3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q);
                     end  
                 end
             end
         end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q));
                     end  
                 end
             end
         end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q));
                     end  
                 end
             end
         end
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% m=0情况
 
 for l=m+1
     for t=1:n-1
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
         end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
     end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
   end
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for l=m+2:2*m+1
     for t=1:n-1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%      
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
         end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
   end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%        
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 s1=0;
 for i=1:4*m+1
     for j=1:n+1
       s1=s1+wty*wtx(j)*u(i,j)*fi(i,j);
     end
 end
% %%%%%%%%%%%%%%%%%%%%%%%%总的F表达式
 F=zeros((2*m+1)*(n-1)+1,1);
 X=zeros((2*m+1)*(n-1)+1,1);
 x=zeros((2*m+1)*(n-1),1);
 f_1=zeros((2*m+1)*(n-1),1);
 f_2=zeros((2*m+1)*(n-1),1);
 for i=1:m
         for  j=1:n-1
             x((n-1)*(i-1)+j)=a(i,j);
             f_1((n-1)*(i-1)+j)=A2(i,j);
             f_2((n-1)*(i-1)+j)=A3(i,j);
          end
 end
 for i=m+1:2*m+1
         for  j=1:n-1
             x((n-1)*(i-1)+j)=b(i-m,j);
             f_1((n-1)*(i-1)+j)=A2(i,j);
             f_2((n-1)*(i-1)+j)=A3(i,j);
          end
 end
 F=[-fja*x+(mu+lemda0)/4*fj3*x+f_1+f_2;s1];
 X(1:(2*m+1)*(n-1),1)=x;
 X((2*m+1)*(n-1)+1,1)=mu;
% %%%%%%%%%%%%%%%%%%%%%%%%总的jacobia
 Fja=zeros((2*m+1)*(n-1)+1);
 F_mu=zeros((2*m+1)*(n-1),1);
 F_w=zeros(1,(2*m+1)*(n-1)+1);
% %%%%%%%%%%%%%%%%%%%%%%%%先求正交项的jacobia
 for i=1:m
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*sin(i*rty(k))*psi(j,l)*fi(k,l);
         end                                     
      end
    end
 end
 for i=m+1
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*cos((i-m-1)*rty(k))*psi1(j,l)*fi(k,l);
         end
      end
    end
 end
 for i=m+2:2*m+1
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*cos((i-m-1)*rty(k))*psi(j,l)*fi(k,l);
         end
      end
    end
 end
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=1:2*m+1
         for j=1:n-1
             F_mu((n-1)*(i-1)+j)=A4(i,j);
         end
   end
 F_mu=F_mu+fj3*x/4; 
 Fja=[-fja+(mu+lemda0)/4*fj3+fja1,F_mu;F_w];
 Fja=sparse(Fja);
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % 以下做循环迭代次数
    X0=X+2e-4;
      k1=0;
      while norm(X-X0)>1e-5&k1<20
             k1=k1+1;
          X0=X;
          X=X0-Fja\F;
%           if k1>30,error('solve x has too many iterates!');end
       x=X(1:(2*m+1)*(n-1),1);  
     for i=1:m
          for  j=1:n-1
               a(i,j)=x((n-1)*(i-1)+j);
          end
  end
  for i=m+1:2*m+1
          for  j=1:n-1
              b(i-m,j)=x((n-1)*(i-1)+j);
          end
  end 
          mu=X((2*m+1)*(n-1)+1,1);
%%%%%%%%%%%%%%%%%%%求第一非线性项，里面高斯数值求积
 u1=zeros(4*m+1,n+1);
      for k=1:4*m+1
         for j=1:n+1
             for l=1:m
                 for t=1:n-1
                     u1(k,j)=u1(k,j)+a(l,t)*sin(l*rty(k))*psi(t,j);   
                 end
             end
         end  
      end
u2=zeros(4*m+1,n+1); 
    for k=1:4*m+1
         for j=1:n+1
             for l=1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi1(t,j);   
                 end
             end
             for l=2:m+1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi(t,j);   
                 end
             end
         end  
    end
u=u1+u2;
 A2=zeros(2*m+1,n-1);
 A3=zeros(2*m+1,n-1);
 A4=zeros(2*m+1,n-1);
 for i=1:m
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*(tau*fi(k,t)+u(k,t))^3;  
         end
      end
     end
 end
 for i=m+1   %%%m=0 的情况 ！！
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*(tau*fi(k,t)+u(k,t))^3;  
         end
      end
     end
 end
 for i=m+2:2*m+1
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*(tau*fi(k,t)+u(k,t))^3;  
         end
      end
     end
 end
   A4=tau*A2;A2=mu*tau*A2;
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求非线性项的jacobia
 fja1=zeros((2*m+1)*(n-1));
 for l=1:m
     for t=1:n-1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*(3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q);
                     end  
                 end
             end
         end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q));
                     end  
                 end
             end
         end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q));
                     end  
                 end
             end
         end
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% m=0情况
 
 for l=m+1
     for t=1:n-1
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
         end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
     end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
   end
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for l=m+2:2*m+1
     for t=1:n-1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%      
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
         end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
   end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%        
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 s1=0;
 for i=1:4*m+1
     for j=1:n+1
       s1=s1+wty*wtx(j)*u(i,j)*fi(i,j);
     end
 end
% %%%%%%%%%%%%%%%%%%%%%%%%总的F表达式
 F=zeros((2*m+1)*(n-1)+1,1);
 X=zeros((2*m+1)*(n-1)+1,1);
 x=zeros((2*m+1)*(n-1),1);
 f_1=zeros((2*m+1)*(n-1),1);
 f_2=zeros((2*m+1)*(n-1),1);
 for i=1:m
         for  j=1:n-1
             x((n-1)*(i-1)+j)=a(i,j);
             f_1((n-1)*(i-1)+j)=A2(i,j);
             f_2((n-1)*(i-1)+j)=A3(i,j);
          end
 end
 for i=m+1:2*m+1
         for  j=1:n-1
             x((n-1)*(i-1)+j)=b(i-m,j);
             f_1((n-1)*(i-1)+j)=A2(i,j);
             f_2((n-1)*(i-1)+j)=A3(i,j);
          end
 end
 F=[-fja*x+(mu+lemda0)/4*fj3*x+f_1+f_2;s1];
 X(1:(2*m+1)*(n-1),1)=x;
 X((2*m+1)*(n-1)+1,1)=mu;
% %%%%%%%%%%%%%%%%%%%%%%%%总的jacobia
 Fja=zeros((2*m+1)*(n-1)+1);
 F_mu=zeros((2*m+1)*(n-1),1);
 F_w=zeros(1,(2*m+1)*(n-1)+1);
% %%%%%%%%%%%%%%%%%%%%%%%%先求正交项的jacobia
 for i=1:m
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*sin(i*rty(k))*psi(j,l)*fi(k,l);
         end                                     
      end
    end
 end
 for i=m+1
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*cos((i-m-1)*rty(k))*psi1(j,l)*fi(k,l);
         end
      end
    end
 end
 for i=m+2:2*m+1
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*cos((i-m-1)*rty(k))*psi(j,l)*fi(k,l);
         end
      end
    end
 end
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=1:2*m+1
         for j=1:n-1
             F_mu((n-1)*(i-1)+j)=A4(i,j);
         end
   end
 F_mu=F_mu+fj3*x/4; 
 Fja=[-fja+(mu+lemda0)/4*fj3+fja1,F_mu;F_w];
 Fja=sparse(Fja);
  end
  mu
  k1
 end
 mu0=mu;
   
% % % %%%%%%下面相当于交换参数
 for   mu=mu0:(-lemda0-mu0)/30:-lemda0 
u1=zeros(4*m+1,n+1);
      for k=1:4*m+1
         for j=1:n+1
             for l=1:m
                 for t=1:n-1
                     u1(k,j)=u1(k,j)+a(l,t)*sin(l*rty(k))*psi(t,j);   
                 end
             end
         end  
      end
u2=zeros(4*m+1,n+1); 
    for k=1:4*m+1
         for j=1:n+1
             for l=1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi1(t,j);   
                 end
             end
             for l=2:m+1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi(t,j);   
                 end
             end
         end  
    end
u=u1+u2;
 A2=zeros(2*m+1,n-1);
 A3=zeros(2*m+1,n-1);
 A4=zeros(2*m+1,n-1);
 A5=zeros(2*m+1,n-1);
 for i=1:m
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*(tau*fi(k,t)+u(k,t))^3;
     A5(i,j)=A5(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*3*(tau*fi(k,t)+u(k,t))^2*fi(k,t);
         end
      end
     end
 end
 for i=m+1   %%%m=0 的情况 ！！
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*(tau*fi(k,t)+u(k,t))^3; 
     A5(i,j)=A5(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*3*(tau*fi(k,t)+u(k,t))^2*fi(k,t);  
         end
      end
     end
 end
 for i=m+2:2*m+1
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*(tau*fi(k,t)+u(k,t))^3;  
     A5(i,j)=A5(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*3*(tau*fi(k,t)+u(k,t))^2*fi(k,t);    
         end
      end
     end
 end
   A4=mu*A2;A2=mu*tau*A2;
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求非线性项的jacobia
 fja1=zeros((2*m+1)*(n-1));
 for l=1:m
     for t=1:n-1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*(3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q);
                     end  
                 end
             end
         end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q));
                     end  
                 end
             end
         end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q));
                     end  
                 end
             end
         end
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% m=0情况
 
 for l=m+1
     for t=1:n-1
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
         end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
     end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
   end
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for l=m+2:2*m+1
     for t=1:n-1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%      
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
         end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
   end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%        
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 s1=0;
 for i=1:4*m+1
     for j=1:n+1
       s1=s1+wty*wtx(j)*u(i,j)*fi(i,j);
     end
 end
% %%%%%%%%%%%%%%%%%%%%%%%%总的F表达式
 F=zeros((2*m+1)*(n-1)+1,1);
 X=zeros((2*m+1)*(n-1)+1,1);
 x=zeros((2*m+1)*(n-1),1);
 f_1=zeros((2*m+1)*(n-1),1);
 f_2=zeros((2*m+1)*(n-1),1);
 f_4=zeros((2*m+1)*(n-1),1);
 for i=1:m
         for  j=1:n-1
             x((n-1)*(i-1)+j)=a(i,j);
             f_1((n-1)*(i-1)+j)=A2(i,j);
             f_2((n-1)*(i-1)+j)=A3(i,j);
             f_4((n-1)*(i-1)+j)=A5(i,j);
          end
 end
 for i=m+1:2*m+1
         for  j=1:n-1
             x((n-1)*(i-1)+j)=b(i-m,j);
             f_1((n-1)*(i-1)+j)=A2(i,j);
             f_2((n-1)*(i-1)+j)=A3(i,j);
             f_4((n-1)*(i-1)+j)=A5(i,j);
          end
 end
 F=[-fja*x+(mu+lemda0)/4*fj3*x+f_1+f_2;s1];
 X(1:(2*m+1)*(n-1),1)=x;
 X((2*m+1)*(n-1)+1,1)=tau;
% %%%%%%%%%%%%%%%%%%%%%%%%总的jacobia
 Fja=zeros((2*m+1)*(n-1)+1);
 F_tau=zeros((2*m+1)*(n-1),1);
 F_w=zeros(1,(2*m+1)*(n-1)+1);
% %%%%%%%%%%%%%%%%%%%%%%%%先求正交项的jacobia
 for i=1:m
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*sin(i*rty(k))*psi(j,l)*fi(k,l);
         end                                     
      end
    end
 end
 for i=m+1
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*cos((i-m-1)*rty(k))*psi1(j,l)*fi(k,l);
         end
      end
    end
 end
 for i=m+2:2*m+1
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*cos((i-m-1)*rty(k))*psi(j,l)*fi(k,l);
         end
      end
    end
 end
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=1:2*m+1
         for j=1:n-1
             F_tau((n-1)*(i-1)+j)=A4(i,j);
         end
   end
 F_tau=F_tau+f_4; 
 Fja=[-fja+(mu+lemda0)/4*fj3+fja1,F_tau;F_w];
 Fja=sparse(Fja);
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % 以下做循环迭代次数
    X0=X+2e-4;
      k1=0;
      while norm(X-X0)>1e-5&k1<20
          k1=k1+1;
          X0=X;
          X=X0-Fja\F;
%           if k1>30,error('solve x has too many iterates!');end
       x=X(1:(2*m+1)*(n-1),1);  
     for i=1:m
          for  j=1:n-1
              a(i,j)=x((n-1)*(i-1)+j);
          end
  end
  for i=m+1:2*m+1
          for  j=1:n-1
              b(i-m,j)=x((n-1)*(i-1)+j);
          end
  end 
          tau=X((2*m+1)*(n-1)+1,1);
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%         
u1=zeros(4*m+1,n+1);
      for k=1:4*m+1
         for j=1:n+1
             for l=1:m
                 for t=1:n-1
                     u1(k,j)=u1(k,j)+a(l,t)*sin(l*rty(k))*psi(t,j);   
                 end
             end
         end  
      end
u2=zeros(4*m+1,n+1); 
    for k=1:4*m+1
         for j=1:n+1
             for l=1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi1(t,j);   
                 end
             end
             for l=2:m+1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi(t,j);   
                 end
             end
         end  
    end
u=u1+u2;
 A2=zeros(2*m+1,n-1);
 A3=zeros(2*m+1,n-1);
 A4=zeros(2*m+1,n-1);
 A5=zeros(2*m+1,n-1);
 for i=1:m
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*(tau*fi(k,t)+u(k,t))^3;
     A5(i,j)=A5(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*sin(i*rty(k))*psi(j,t)*3*(tau*fi(k,t)+u(k,t))^2*fi(k,t);
         end
      end
     end
 end
 for i=m+1   %%%m=0 的情况 ！！
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*(tau*fi(k,t)+u(k,t))^3; 
     A5(i,j)=A5(i,j)+1/(2*pi)*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi1(j,t)*3*(tau*fi(k,t)+u(k,t))^2*fi(k,t);  
         end
      end
     end
 end
 for i=m+2:2*m+1
     for j=1:n-1
      for k=1:4*m+1
         for t=1:n+1
     A2(i,j)=A2(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*fi(k,t);
     A3(i,j)=A3(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*(tau*fi(k,t)+u(k,t))^3;  
     A5(i,j)=A5(i,j)+1/pi*wty*wtx(t)*(rtx(t)+1)/4*cos((i-m-1)*rty(k))*psi(j,t)*3*(tau*fi(k,t)+u(k,t))^2*fi(k,t);    
         end
      end
     end
 end
   A4=mu*A2;A2=mu*tau*A2;
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%求u在每个高斯点的值
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%求非线性项的jacobia
 fja1=zeros((2*m+1)*(n-1));
 for l=1:m
     for t=1:n-1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*(3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q);
                     end  
                 end
             end
         end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q));
                     end  
                 end
             end
         end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*sin(l*rty(k))*psi(t,q));
                     end  
                 end
             end
         end
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% m=0情况
 
 for l=m+1
     for t=1:n-1
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%     
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
         end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
     end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/(2*pi)*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi1(t,q));
                     end
                 end
             end
   end
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%       
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for l=m+2:2*m+1
     for t=1:n-1
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%      
         for i=1:m
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*sin(i*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
         end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi1(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
   end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 for i=m+2:2*m+1
             for j=1:n-1
                 for k=1:4*m+1
                     for q=1:n+1
                         fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)=fja1((n-1)*(l-1)+t,(n-1)*(i-1)+j)+1/pi*wty*wtx(q)*(rtx(q)+1)/4*cos((i-m-1)*rty(k))*psi(j,q)*((3*(tau*fi(k,q)+u(k,q))^2)*cos((l-m-1)*rty(k))*psi(t,q));
                     end
                 end
             end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%        
     end
 end
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 s1=0;
 for i=1:4*m+1
     for j=1:n+1
       s1=s1+wty*wtx(j)*u(i,j)*fi(i,j);
     end
 end
% %%%%%%%%%%%%%%%%%%%%%%%%总的F表达式
 F=zeros((2*m+1)*(n-1)+1,1);
 X=zeros((2*m+1)*(n-1)+1,1);
 x=zeros((2*m+1)*(n-1),1);
 f_1=zeros((2*m+1)*(n-1),1);
 f_2=zeros((2*m+1)*(n-1),1);
 f_4=zeros((2*m+1)*(n-1),1);
 for i=1:m
         for  j=1:n-1
             x((n-1)*(i-1)+j)=a(i,j);
             f_1((n-1)*(i-1)+j)=A2(i,j);
             f_2((n-1)*(i-1)+j)=A3(i,j);
             f_4((n-1)*(i-1)+j)=A5(i,j);
          end
 end
 for i=m+1:2*m+1
         for  j=1:n-1
             x((n-1)*(i-1)+j)=b(i-m,j);
             f_1((n-1)*(i-1)+j)=A2(i,j);
             f_2((n-1)*(i-1)+j)=A3(i,j);
             f_4((n-1)*(i-1)+j)=A5(i,j);
          end
 end
 F=[-fja*x+(mu+lemda0)/4*fj3*x+f_1+f_2;s1];
 X(1:(2*m+1)*(n-1),1)=x;
 X((2*m+1)*(n-1)+1,1)=tau;
% %%%%%%%%%%%%%%%%%%%%%%%%总的jacobia
 Fja=zeros((2*m+1)*(n-1)+1);
 F_tau=zeros((2*m+1)*(n-1),1);
 F_w=zeros(1,(2*m+1)*(n-1)+1);
% %%%%%%%%%%%%%%%%%%%%%%%%先求正交项的jacobia
 for i=1:m
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*sin(i*rty(k))*psi(j,l)*fi(k,l);
         end                                     
      end
    end
 end
 for i=m+1
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*cos((i-m-1)*rty(k))*psi1(j,l)*fi(k,l);
         end
      end
    end
 end
 for i=m+2:2*m+1
     for j=1:n-1
      F_w((n-1)*(i-1)+j)=0;
      for k=1:4*m+1
         for l=1:n+1
             F_w((n-1)*(i-1)+j)=F_w((n-1)*(i-1)+j)+wty*wtx(l)*cos((i-m-1)*rty(k))*psi(j,l)*fi(k,l);
         end
      end
    end
 end
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   for i=1:2*m+1
         for j=1:n-1
             F_tau((n-1)*(i-1)+j)=A4(i,j);
         end
   end
 F_tau=F_tau+f_4; 
 Fja=[-fja+(mu+lemda0)/4*fj3+fja1,F_tau;F_w];
 Fja=sparse(Fja);
 end
  -lemda0-mu
  k1
  end
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%结果汇总
 u1=zeros(4*m+1,n+1);
      for k=1:4*m+1
         for j=1:n+1
             for l=1:m
                 for t=1:n-1
                     u1(k,j)=u1(k,j)+a(l,t)*sin(l*rty(k))*psi(t,j);   
                 end
             end
         end  
      end
u2=zeros(4*m+1,n+1); 
    for k=1:4*m+1
         for j=1:n+1
             for l=1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi1(t,j);   
                 end
             end
             for l=2:m+1
                 for t=1:n-1
                     u2(k,j)=u2(k,j)+b(l,t)*cos((l-1)*rty(k))*psi(t,j);   
                 end
             end
         end  
    end
u=u1+u2;
u=tau*fi+u;
% % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%下面程序是画图用的 ！
rtx=(rtx+1)/2;
a1=0:0.025:1;
b1=[0:0.05:2*pi]';
z1=interp2(rtx,rty,u,a1,b1,'spline');
x1=cos(b1)*a1;
y1=sin(b1)*a1;
meshc(x1,y1,z1);
% % cs=contour(x1,y1,z1,50)
% % clabel(cs)
% % colorbar
% view(3)
% %  AXIS([-1 1 -1 1 0 14])
