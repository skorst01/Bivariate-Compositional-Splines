function M=matrix_of_fcional(knots,k,der,per)

%% COMPUTATION OF MATRIX WITH SCALAR PRODUCT OF B-SPLINE

% INPUT 
% knots...increasing sequence of knots
% k.......degree of spline
% der.....degree of derivation in functional, der=0,1,...,k-1

% OUTPUT 
% M...matrix of scalar product of B-spline

if der>k-1 disp('degree of derivation must be from the set {1,...,k-1}, where k is the degree of spline');M=[];
else
    M=[];   
    n=length(knots);
    if nargin==3
        Knots=augknt(knots,k+1-der);
    else
        Knots=peruzly(knots,k);
    end
    if nargin==3
        for r=0:k-der
            for i=1:n+k-1-der-r
%                 Knots(i:i+k+1-der)         
%                 Knots(i+r:i+r+k+1-der)
                sp1=spmak(Knots(i:i+k+1-der),1);    
                sp2=spmak(Knots(i+r:i+r+k+1-der),1);    
                spd2=fncmb(sp1,'*',sp2);    
                spd2int=fnint(spd2);    
                M(i,i+r)=fnval(spd2int,Knots(i+k+1-der))-fnval(spd2int,Knots(i+r)); 
                M(i+r,i)=M(i,i+r);
            end
        end
    else
        for r=0:k-der
            for i=1:n-1-der-r
                if i<k
                    sp1=fncmb(spmak(Knots(i:i+k+1-der),1),'+',spmak(Knots(n+i-k-1+der:n+i),1));
                else
                    sp1=spmak(Knots(i:i+k+1-der),1);
                end
                if i+r<k
                    sp2=fncmb(spmak(Knots(i+r:i+r+k+1-der),1),'+',spmak(Knots(n+i+r-k-1+der:n+i+r),1));
                else
                    sp2=spmak(Knots(i+r:i+r+k+1-der),1);
                end
                spd2=fncmb(sp1,'*',sp2);
                spd2int=fnint(spd2);
                M(i,i+r)=fnval(spd2int,Knots(i+k+1-der))-fnval(spd2int,Knots(i+r));
                M(i+r,i)=M(i,i+r);
            end
        end
    end
end