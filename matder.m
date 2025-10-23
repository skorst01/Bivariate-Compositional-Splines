function Sder=matder(knots,k,der,per)

%% COMPUTATION OF MATRIX WHICH ARRISED IN DIFFERENTIATION OF SPLINE

% INPUT
% knots...increasing sequence of knots
% k.......degree of spline
% der.....degree of derivation in functional, der=0,1,...,k-1

% OUTPUT
% Sder...matrix which arrised in differentiation of spline

if der>k-1 disp('degree of derivation must be from the set {1,...,k-1}, where k is the degree of spline');Sder=[];
else
    n=length(knots);
    if nargin==4     
        Knots=peruzly(knots,k);
        g=n;
    else
        Knots=augknt(knots,k+1);
        g=n+k;
    end
    if der==0
        if nargin==4
            Sder=eye(n-1);
        else
            Sder=eye(n+k-1);
        end
    else
        Sder=eye(g-1);
        for j=1:der
            L=spdiags([-1.*ones(g-j,1),ones(g-j,1)],0:1,g-1-j,g-j);
            L=full(L);
%             Knots(k+2:g+k-j)  
%             Knots(j+1:g-1)
            ee=Knots(k+2:g+k-j)-Knots(j+1:g-1);
            D=(k+1-j).*diag(1./ee);
            Sder=D*L*Sder;
        end   
    end
end