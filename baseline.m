function [Base, Corrected_Spectrum]=baseline(Spectrum,iterations)
%Input
%-------
%Spectrum: vector of size (N*1)
%Output
%-------
%Base: Identified Baseline vector of size (N*1)
%Corrected_Spectrum: Corrected Spectrum vector of size (N*1)

% Initiation parameters
l=length(Spectrum);  
lp=ceil(0.5*l);
n=1;
flag1=0;
itir = 0;

% Expanding the signal front and end with constant baseline values
S=[ones(lp,1)*Spectrum(1) ; Spectrum ; ones(lp,1)*Spectrum(l)];
initial_spectrum = S;
% l2=length(S);

    while flag1==0
    
    n=n+2;
    i=(n-1)/2;
        
    % [Baseline, stripping]=peak_stripping(S,n);
    
    % creating a smoothed function of the data
    y=sgolayfilt(S,0,n);
    h=length(S);

    % Pre-define the baseline vector
    Baseline=zeros(h,1);

    % Optimization choosing for every point the signal with lower peaks
    for c=1:1:h
       if S(c)>y(c)
           Baseline(c)=y(c);
       else
           Baseline(c)=S(c);
       end
    end
    
    % Calculating the difference between optimized and prior
    A(i)=trapz(S-Baseline);
    Stripped_Spectrum{i}=Baseline;

    % Setting the optimized function to become the new target function
    S=Baseline;
    
    % Do this a given amount of times
    if iterations > 100
        if i == iterations
           i_min=i-1;
           flag1=1;
        end
        % or optimize where it finds change point in diff(previous
        % optimized and next optimized function at least two flippoints,
        % e.g. area becoming smaller and then larger.
    else
        if i>3
            if A(i-1)<A(i-2) && A(i-1)<A(i)
                itir = 1+itir;
                if itir == 2 | i>150
                i_min=i-1;
                flag1=1;
                end
            end 
        end
    end
    end

% Defining the output
Base=Stripped_Spectrum{i_min}; 
Corrected_Spectrum=initial_spectrum-Base; 

% Cutting off the artificial baseline edges
Corrected_Spectrum=Corrected_Spectrum(lp+1:lp+l);
Base=Base(lp+1:lp+l);

end

% figure,plot(Base),hold on, plot(Corrected_Spectrum),hold on,plot(Spectrum)