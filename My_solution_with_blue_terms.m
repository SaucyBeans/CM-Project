%% 
%Parameters
L_x=10;
H=5;
N_x=128; %Number of x points
N_z=64; %Number of z points
U_0=1.0;
%grids
x=linspace(0,L_x,N_x+1);
z=linspace(0,H,N_z);
dx=x(2)-x(1);
dz=z(2)-z(1);
%vt and Paramters
U_ref=0.1;
z_ref=H;
alpha=2.0;
z_col=z(:);             
z_nd =z_col/z_ref;     
z_pow=z_nd.^alpha;    
v =U_ref*z_pow;

%Finite-difference matrices in z (no spdiags)
D_1=zeros(N_z,N_z);
D_2=zeros(N_z,N_z);
% central differences
for j=2:N_z-1
    % First derivative 
    D_1(j,j-1)=-0.5/dz;
    D_1(j,j+1)= 0.5/dz;
    % Second derivative
    D_2(j,j-1)= 1/dz^2;
    D_2(j,j)  =-2/dz^2;
    D_2(j,j+1)= 1/dz^2;
end
D_2(1,1)=-2/dz^2;
D_2(1,2)= 2/dz^2;
D_1(1,1)=-1/dz;
D_1(1,2)= 1/dz;
D_2(N_z,N_z-1)= 2/dz^2;
D_2(N_z,N_z)=-2/dz^2;
D_1(N_z,N_z-1)=-1/dz;
D_1(N_z,N_z)= 1/dz;

% f_x term
V=diag(v);
A=-2.0;
x_0=L_x/2;
z_0=H/3;
sigma_x=0.5;
sigma_z=0.8;
[X,Z]=meshgrid(x,z);
f_x=-A*exp(-((X-x_0).^2/(2*sigma_x^2)+(Z-z_0).^2/(2*sigma_z^2)));
%FFT
f_x_hat=fft(f_x,[],2);
%Wavenumbers
n=[0:(N_x/2),-N_x/2+1:-1];
k_vec=2*pi*n/L_x;


u_hat=zeros(N_z,N_x);
w_hat=zeros(N_z,N_x);
p_hat=zeros(N_z,N_x);
I_z=eye(N_z);
Z=zeros(N_z,N_z);
for j=1:N_x
    k=k_vec(j);
    if k==0
        u_hat(:,j)=0;
        w_hat(:,j)=0;
        p_hat(:,j)=0;
        continue
    end
    b_1=f_x_hat(:,j);
    b_2=zeros(N_z,1);
    b_3=zeros(N_z,1);
    A_11=1i*U_0*k*I_z-V*D_2;
    A_22=1i*U_0*k*I_z-V*D_2;
    A_13=1i*k*I_z;
    A_23=D_1;
    A_31=1i*k*I_z;
    A_32=D_1;
    A_22(1,:)=0;
    A_22(1,1)=1;
    A_23(1,:)=0;
    b_2(1)=0;
    A_k=[A_11,Z,A_13;
         Z,A_22,A_23;
         A_31,A_32,Z];
    b_k=[b_1;
         b_2;
         b_3];
    q_k=A_k\b_k;
    u_hat(:,j)=q_k(1:N_z);
    w_hat(:,j)=q_k(N_z+1:2*N_z);
    p_hat(:,j)=q_k(2*N_z+1:3*N_z);
end
%Inverse FFT
u=real(ifft(u_hat,[],2));
w=real(ifft(w_hat,[],2));
p=real(ifft(p_hat,[],2));

%plots
%plots

%Use first N_x x-points to match u,w size
x_plot=x(1:N_x);

% 1) Contour of vertical velocity w(x,z)
figure
contourf(x_plot,z,w,30,'LineStyle','none')
colorbar
xlabel('x')
ylabel('z')
title('Vertical velocity w(x,z)')
set(gca,'YDir','normal')

% 2) Contour of horizontal velocity u(x,z)
figure
contourf(x_plot,z,u,30,'LineStyle','none')
colorbar
xlabel('x')
ylabel('z')
title('Horizontal velocity u(x,z)')
set(gca,'YDir','normal')

% 3) Velocity vectors (subsampled for readability)
skip_x=4;
skip_z=2;
[Xq,Zq]=meshgrid(x_plot(1:skip_x:end),z(1:skip_z:end));
Uq     =u(1:skip_z:end,1:skip_x:end);
Wq     =w(1:skip_z:end,1:skip_x:end);

figure
quiver(Xq,Zq,Uq,Wq)
xlabel('x')
ylabel('z')
title('Velocity field (u,w)')
set(gca,'YDir','normal')
axis tight


