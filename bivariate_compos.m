%% Bivariate compositional splines with zero integral
%
%% Input
%  alfa ........... smoothing parameter
%  k .............. degree of spline in x 
%  derx ........... degree of derivative of spline in x
%  l .............. degree of spline in y
%  dery ........... degree of derivative of spline in y
%  x .............. data - first variable
%  y .............. data - second variable
%  F .............. functional values
%  lambda ......... knots in x
%  mi ............. knots in y
%
%
%% Output
%  R .............. matrix of ZB-spline coefficients
%  B .............. matrix of B-spline coefficients
%  B_int .......... matrix of B-spline coefficients of interactive part
%  B_int .......... matrix of B-spline coefficients of independent part
%  SSE ............ ctvercova chyba aproximace


function [R,B,B_int,B_ind,SSE] = bivariate_compos(alfa,k,derx,l,dery,x,y,F,lambda,mi)

%% Inicialization
nx=length(lambda);      
g=length(lambda)-2;     
ny=length(mi);          
h=length(mi)-2;         

% extended sequencies of knots
Lambda=augknt(lambda,k+1);
Mi=augknt(mi,l+1);

% grid
xx=lambda(1):0.1:lambda(end);
yy=mi(1):0.1:mi(end);
[Xd,Yd]=meshgrid(xx,yy); 


%% Calculation of matrices

% Dx, Dy, D
ex=Lambda(k+2:nx+2*k)-Lambda(1:nx+k-1);
Dx=(k+1).*diag(1./ex);
ey=Mi(l+2:ny+2*l)-Mi(1:ny+l-1);
Dy=(l+1).*diag(1./ey);
D=kron(Dy,Dx);

% Kx, Ky, K
Kx = spdiags([-1.*ones(nx+k-1,1),+1.*ones(nx+k-1,1)],-1:0,nx+k-1,nx+k-2);   
Ky = spdiags([-1.*ones(ny+l-1,1),+1.*ones(ny+l-1,1)],-1:0,ny+l-1,ny+l-2);   
K = kron(Ky,Kx);

% Sx, Sy, S 
Sx=matder(lambda,k,derx);
Sy=matder(mi,l,dery);
S = kron(Sy,Sx);

% Mx, My, M
Mx = matrix_of_fcional(lambda,k,derx);
My = matrix_of_fcional(mi,l,dery);
M = kron(My,Mx);

% N
N = K.'*D.'*S.'*M*S*D*K;

% B-spline colocation matrices
Cx=spcol(Lambda,k+1,x);
Cy=spcol(Mi,l+1,y);

% ZB-spline colocation matrices
zx = Cx*Dx*Kx;
zy = Cy*Dy*Ky;
Z_tenz = kron(zy,zx);

Zy = kron(zy,ones([length(y),1]));
Zx = kron(ones([length(x),1]),zx);


%% Solution of the system of linear equations
csF = F(:);
P = [Z_tenz.'*csF;
    Zy.'*csF;
    Zx.'*csF];
L = [alfa*N+Z_tenz.'*Z_tenz, Z_tenz.'*Zy, Z_tenz.'*Zx;
    Zy.'*Z_tenz, Zy.'*Zy, Zy.'*Zx;
    Zx.'*Z_tenz, Zx.'*Zy, Zx.'*Zx];

csR = pinv(L)*P;

% coefficients u, v a Z
v = csR(length(P)-length(Zx.'*csF)+1:length(P));
u = csR(length(P)-length(Zy.'*csF)-length(Zx.'*csF)+1:length(P)-length(Zx.'*csF));
csZ = csR(1:length(P)-length(u)-length(v));
Z = reshape(csZ,g+k,h+l);
R = [Z,v;u.',0];

%% Graphs

U=u*ones(1,length(xx));
V=v*ones(1,length(yy));

Bx=spcol(Lambda,k+1,xx);
By=spcol(Mi,l+1,yy);

s = Bx*Dx*Kx*Z*Ky.'*Dy.'*By.' + U.'*Ky.'*Dy.'*By.' + Bx*Dx*Kx*V;

U_ext=u*ones(1,length(Z)+1);
V_ext=v*ones(1,length(Z)+1);

B = Dx*Kx*Z*Ky.'*Dy.' + U_ext.'*Ky.'*Dy + Dx*Kx*V_ext;
sp = spmak({Lambda,Mi},B);

figure
fnplt(sp)
title('ZB - spline representation')
hold on
sx=reshape(repmat(x,length(x),1),1,length(x)*length(y));
sy=reshape(repmat(y,1,length(y)),1,length(x)*length(y));
sz=reshape(transpose(F),1,length(x)*length(y));
scatter3(sx,sy,sz,'o','black','filled')


%% Interactive part
int = Bx*Dx*Kx*Z*Ky.'*Dy.'*By.';

B_int = Dx*Kx*Z*Ky.'*Dy.';
sp_int = spmak({Lambda,Mi},B_int);

figure
fnplt(sp_int)
title('Interactive part')


%% Independent part
ind = U.'*Ky.'*Dy.'*By.' + Bx*Dx*Kx*V;

B_ind = U_ext.'*Ky.'*Dy + Dx*Kx*V_ext;
sp_ind = spmak({Lambda,Mi},B_ind);

figure
fnplt(sp_ind)
title('Independent part')


%% Integrals check
xx_I = x(1):0.01:x(end);
yy_I = y(1):0.01:y(end);
U_I=u*ones(1,length(xx_I));
V_I=v*ones(1,length(yy_I));
Bx_I = spcol(Lambda,k+1,xx_I);
By_I = spcol(Mi,l+1,yy_I);

s_I = Bx_I*Dx*Kx*Z*Ky.'*Dy.'*By_I.' + U_I.'*Ky.'*Dy.'*By_I.' + Bx_I*Dx*Kx*V_I;
int_I = Bx_I*Dx*Kx*Z*Ky.'*Dy.'*By_I.';
ind_I = U_I.'*Ky.'*Dy.'*By_I.' + Bx_I*Dx*Kx*V_I;

I = trapz(yy_I,trapz(xx_I,s_I,1))
I_int = trapz(yy_I,trapz(xx_I,int_I,1))
I_ind = trapz(yy_I,trapz(xx_I,ind_I,1))

%% iclr
xx_iclr = lambda(1):0.001:lambda(end);
yy_iclr = mi(1):0.001:mi(end);
zz_iclr = fnval(sp,{xx_iclr,yy_iclr});
exp_zz_iclr = exp(zz_iclr);

vol = trapz(yy_iclr,trapz(xx_iclr,exp_zz_iclr,1));
i_zz = exp_zz_iclr./vol;

figure
[Xd_iclr,Yd_iclr] = meshgrid(xx_iclr,yy_iclr); 
mesh(Xd_iclr,Yd_iclr,i_zz');
title('Compositional spline')

zz_int_iclr = fnval(sp_int,{xx_iclr,yy_iclr});
exp_zz_int_iclr = exp(zz_int_iclr);

vol = trapz(yy_iclr,trapz(xx_iclr,exp_zz_int_iclr,1));
i_zz_int = exp_zz_int_iclr./vol;

figure
[Xd_iclr,Yd_iclr] = meshgrid(xx_iclr,yy_iclr); 
mesh(Xd_iclr,Yd_iclr,i_zz_int');
title('Compositional spline - interactive part')

zz_ind_iclr = fnval(sp_ind,{xx_iclr,yy_iclr});
exp_zz_ind_iclr = exp(zz_ind_iclr);

vol = trapz(yy_iclr,trapz(xx_iclr,exp_zz_ind_iclr,1));
i_zz_ind = exp_zz_ind_iclr./vol;

figure
[Xd_iclr,Yd_iclr] = meshgrid(xx_iclr,yy_iclr); 
mesh(Xd_iclr,Yd_iclr,i_zz_ind');
title('Compositional spline - independent part')


%% SSE
val = fnval(sp,{x,y}); 
SSE = sum(odchylky(:).^2);

%% Norms
% interactive part
Mfx = matrix_of_fcional(lambda,k,0);
Mfy = matrix_of_fcional(mi,l,0);
Mf = kron(Mfy,Mfx);
norm_int = sqrt(csZ.'*K.'*D.'*Mf*D*K*csZ);

% independent part
csB_ind = B_ind(:);
norm_ind = sqrt(csB_ind.'*Mf*csB_ind);

% spline
csB = B(:);
norm_s = sqrt(csB.'*Mf*csB);

% check
norm_check = sqrt(norm_int^2 + norm_ind^2);










