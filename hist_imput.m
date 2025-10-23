%% Imputation of histogram values
% input:
%   H ....... original histogram data
%   p ....... parameter (default p=2/3)
%   it ...... number of iterations
%
% output:
%   H_output .... imputed histogram

function [H_output] = hist_imput(H,p,it)

Href=H;
Hsize=size(H);
nrow=Hsize(1);
ncol=Hsize(2);

%%
for k=1:it
    
    if H(1,1)==0
        if H(2,1)==0 & H(1,2)==0
            Href(1,1)=0;
        elseif H(2,1)==0
            Href(1,1)=H(1,2)*p;
        elseif H(1,2)==0
            Href(1,1)=H(2,1)*p;
        else
            Href(1,1)=geomean([H(1,2),H(2,1)])*p;
        end
    end
    
    if H(nrow,1)==0
        if H(nrow-1,1)==0 & H(nrow,2)==0
            Href(nrow,1)=0;
        elseif H(nrow-1,1)==0
            Href(nrow,1)=H(nrow,2)*p;
        elseif H(nrow,2)==0
            Href(nrow,1)=H(nrow-1,1)*p;
        else
            Href(nrow,1)=geomean([H(nrow-1,1),H(nrow,2)])*p;
        end
    end
    
    if H(1,ncol)==0
        if H(2,ncol)==0 & H(1,ncol-1)==0
            Href(1,ncol)=0;
        elseif H(2,ncol)==0
            Href(1,ncol)=H(1,ncol-1)*p;
        elseif H(1,ncol-1)==0
            Href(1,ncol)=H(2,ncol)*p;
        else
            Href(1,ncol)=geomean([H(1,ncol-1),H(2,ncol)])*p;
        end
    end
    
    if H(nrow,ncol)==0
        if H(nrow-1,ncol)==0 & H(nrow,ncol-1)==0
            Href(nrow,ncol)=0;
        elseif H(nrow-1,ncol)==0
            Href(nrow,ncol)=H(nrow,ncol-1)*p;
        elseif H(nrow,ncol-1)==0
            Href(nrow,ncol)=H(nrow-1,ncol)*p;
        else
            Href(nrow,ncol)=geomean([H(nrow-1,ncol),H(nrow,ncol-1)])*p;
        end
    end
    
    for j=2:ncol-1
        if H(1,j)==0
            if H(1,j-1)==0 & H(1,j+1)==0 & H(2,j)==0
                Href(1,j)=0;
            elseif H(1,j-1)==0 & H(1,j+1)==0
                Href(1,j)=H(2,j)*p;
            elseif H(1,j+1)==0 & H(2,j)==0
                Href(1,j)=H(1,j-1)*p;
            elseif H(1,j-1)==0 & H(2,j)==0
                Href(1,j)=H(1,j+1)*p;
            elseif H(1,j-1)==0
                Href(1,j)=geomean([H(1,j+1),H(2,j)])*p;
            elseif H(1,j+1)==0
                Href(1,j)=geomean([H(1,j-1),H(2,j)])*p;
            elseif H(2,j)==0
                Href(1,j)=geomean([H(1,j-1),H(1,j+1)])*p;
            else
                Href(1,j)=geomean([H(1,j-1),H(1,j+1),H(2,j)])*p;
            end
        end
    end
    
    for j=2:ncol-1
        if H(nrow,j)==0
            if H(nrow,j-1)==0 & H(nrow,j+1)==0 & H(nrow-1,j)==0
                Href(nrow,j)=0;
            elseif H(nrow,j-1)==0 & H(nrow,j+1)==0
                Href(nrow,j)=H(nrow-1,j)*p;
            elseif H(nrow,j+1)==0 & H(nrow-1,j)==0
                Href(nrow,j)=H(nrow,j-1)*p;
            elseif H(nrow,j-1)==0 & H(nrow-1,j)==0
                Href(nrow,j)=H(nrow,j+1)*p;
            elseif H(nrow,j-1)==0
                Href(nrow,j)=geomean([H(nrow,j+1),H(nrow-1,j)])*p;
            elseif H(nrow,j+1)==0
                Href(nrow,j)=geomean([H(nrow,j-1),H(nrow-1,j)])*p;
            elseif H(nrow-1,j)==0
                Href(nrow,j)=geomean([H(nrow,j-1),H(nrow,j+1)])*p;
            else
                Href(nrow,j)=geomean([H(nrow,j-1),H(nrow,j+1),H(nrow-1,j)])*p;
            end
        end
    end
    
    for i=2:nrow-1
        if H(i,1)==0
            if H(i-1,1)==0 & H(i+1,1)==0 & H(i,2)==0
                Href(i,1)=0;
            elseif H(i-1,1)==0 & H(i,2)==0
                Href(i,1)=H(i+1,1)*p;
            elseif H(i+1,1)==0 & H(i,2)==0
                Href(i,1)=H(i-1,1)*p;
            elseif H(i-1,1)==0 & H(i+1,1)==0
                Href(i,1)=H(i,2)*p;
            elseif H(i-1,1)==0
                Href(i,1)=geomean([H(i+1,1),H(i,2)])*p;
            elseif H(i,2)==0
                Href(i,1)=geomean([H(i-1,1),H(i+1,1)])*p;
            elseif H(i+1,1)==0
                Href(i,1)=geomean([H(i-1,1),H(i,2)])*p;
            else
                Href(i,1)=geomean([H(i-1,1),H(i+1,1),H(i,2)])*p;
            end
        end
    end
    
    for i=2:nrow-1
        if H(i,ncol)==0
            if H(i-1,ncol)==0 & H(i+1,ncol)==0 & H(i,ncol-1)==0
                Href(i,ncol)=0;
            elseif H(i-1,ncol)==0 & H(i,ncol-1)==0
                Href(i,ncol)=H(i+1,ncol)*p;
            elseif H(i+1,ncol)==0 & H(i,ncol-1)==0
                Href(i,ncol)=H(i-1,ncol)*p;
            elseif H(i-1,ncol)==0 & H(i+1,ncol)==0
                Href(i,ncol)=H(i,ncol-1)*p;
            elseif H(i-1,ncol)==0
                Href(i,ncol)=geomean([H(i+1,ncol),H(i,ncol-1)])*p;
            elseif H(i,ncol-1)==0
                Href(i,ncol)=geomean([H(i-1,ncol),H(i+1,ncol)])*p;
            elseif H(i+1,ncol)==0
                Href(i,ncol)=geomean([H(i-1,ncol),H(i,ncol-1)])*p;
            else
                Href(i,ncol)=geomean([H(i-1,ncol),H(i+1,ncol),H(i,ncol-1)])*p;
            end
        end
    end
    
    for i=2:nrow-1
        for j=2:ncol-1
            if H(i,j)==0
                if H(i-1,j)==0 & H(i,j+1)==0 & H(i+1,j)==0 & H(i,j-1)==0
                    Href(i,j)=0;
                elseif H(i-1,j)==0 & H(i,j+1)==0 & H(i+1,j)==0
                    Href(i,j)=H(i,j-1)*p;
                elseif H(i,j+1)==0 & H(i+1,j)==0 & H(i,j-1)==0
                    Href(i,j)=H(i-1,j)*p;
                elseif H(i+1,j)==0 & H(i,j-1)==0 & H(i-1,j)==0
                    Href(i,j)=H(i,j+1)*p;
                elseif H(i,j-1)==0 & H(i-1,j)==0 & H(i,j+1)==0
                    Href(i,j)=H(i+1,j)*p;
                elseif H(i-1,j)==0 & H(i,j+1)==0
                    Href(i,j)=geomean([H(i,j-1),H(i+1,j)])*p;
                elseif H(i,j-1)==0 & H(i+1,j)==0
                    Href(i,j)=geomean([H(i-1,j),H(i,j+1)])*p;
                elseif H(i,j-1)==0 & H(i-1,j)==0
                    Href(i,j)=geomean([H(i,j+1),H(i+1,j)])*p;
                elseif H(i,j+1)==0 & H(i+1,j)==0
                    Href(i,j)=geomean([H(i,j-1),H(i-1,j)])*p;
                elseif H(i-1,j)==0 & H(i+1,j)==0
                    Href(i,j)=geomean([H(i,j-1),H(i,j+1)])*p;
                elseif H(i,j-1)==0 & H(i,j+1)==0
                    Href(i,j)=geomean([H(i-1,j),H(i+1,j)])*p;
                elseif H(i-1,j)==0
                    Href(i,j)=geomean([H(i,j+1),H(i+1,j),H(i,j-1)])*p;
                elseif H(i,j+1)==0
                    Href(i,j)=geomean([H(i+1,j),H(i,j-1),H(i-1,j)])*p;
                elseif H(i+1,j)==0
                    Href(i,j)=geomean([H(i,j-1),H(i-1,j),H(i,j+1)])*p;
                elseif H(i,j-1)==0
                    Href(i,j)=geomean([H(i-1,j),H(i,j+1),H(i+1,j)])*p;
                else
                    Href(i,j)=geomean([H(i-1,j),H(i,j+1),H(i+1,j),H(i,j-1)])*p;
                end
            end
        end
    end
    
    if Href(:)~=0
        disp('end of the calculation')
        disp(k)
        H_output=Href;
        disp(H_output)
        return
    end
    
    if k==it
        disp('maximum number of iterations reached')
        disp(Href)
    end
    
    H=Href;
    
end























