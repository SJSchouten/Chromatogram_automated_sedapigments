function [T,pk,coreint,removed_spectrum,merged]=chromstrip(input,artificial,nr,pk,meta,data,iteration)

for i = 1:nr.samples

    % Find the peaks
    [pk.pks{i},pk.locs{i},pk.widths{i},pk.proms{i}] = findpeaks(input{i}(:,2),input{i}(:,1),'annotate','extents','MinPeakWidth',pk.minwidth, ...
        'WidthReference','halfheight','MinPeakProminence',pk.minpromi);

    % Now fill up samples without any peaks
    if isempty(pk.widths{i}) == 1
       pk.widths{i} = NaN;
       pk.locs{i} = NaN;
       pk.pks{i} = NaN;
       pk.proms{i} = NaN;
    end
end

fprintf("peaks found wait... \n")

for i = 1:nr.samples  
    if ~isnan(pk.widths{i})
    for a = 1:length(pk.widths{i})
        
        % workspace for gaussians
        x{i}(:,a) = pk.locs{i}(a)-pk.widths{i}(a)*2:(pk.widths{i}(a)*2)/100:pk.locs{i}(a)+pk.widths{i}(a)*2;
        
        % list of possible sigmas
        lst = 0.05:0.01:0.30;
        for z = 1:length(lst)
            zn = lst(z);

            % Gaussian distribution generation
            ytm{z} = normpdf(x{i}(:,a),pk.locs{i}(a),zn);
            ytm{z}(:,a) = ytm{z}./max(ytm{z})*pk.pks{i}(a);

            % use gaussian at sigma 0.12 to cut the data for targeting
            % function
            std = normpdf(x{i}(:,a),pk.locs{i}(a),lst(15));
            std = std./max(std)*pk.pks{i}(a);

            % cutting the original dataset at 30% interval of gausian 
            % determining the boundaries
            indo = std > pk.pks{i}(a)*nr.peakclearance;
            ind1 = find(round(input{1}(:,1),2) == round(min(x{i}(indo,a)),2));
            if round(min(x{i}(:,a)),2) < nr.chromcut(1); ind1 = find(round(input{1}(:,1),2) == nr.chromcut(1)); end
            ind1 = min(ind1);
            ind2 = find(round(input{1}(:,1),2) == round(max(x{i}(indo,a)),2));
            if round(max(x{i}(:,a)),2) > nr.chromcut(2); ind2 = find(round(input{1}(:,1),2) == nr.chromcut(2)); end
            ind2 = min(ind2);
            % cutting
            cut_d = input{i}(ind1:ind2,1);
            cut_y = input{i}(ind1:ind2,2);
            % cut_y = cut_y(ind1:ind2,1);

            % cutting the gaussian itself for comparrison
            xq = x{i}(indo,a);

            % resample at given interval by linear interpolation
            vq = interp1(cut_d,cut_y,xq,'linear'); %compute new y values

            % Computing the MSE
            zm{i}(z,a) = nanmean((vq-ytm{z}(indo,a)).^2);
        end
    end
    % optimizing MSE
    pk.optimal{i} = zm{i}-min(zm{i},[],1) == 0;
    pk.optimal{i} = sum(pk.optimal{i}.*lst');
    else
    pk.optimal{i} = NaN;
    x{i} = NaN;
    end
end

fprintf("sigma determined wait... \n")

clear lst vq xq cut_y cut_d ind1 ind2 indo x std i a z ytm zm

coreint.areas = nan(nr.samples,max(cellfun(@length,pk.locs)));
coreint.rettimes = nan(nr.samples,max(cellfun(@length,pk.locs)));

for i = 1:nr.samples

    if ~isnan(pk.widths{i})
        xx{i} = artificial{i}(:,1);
        yy{i} = artificial{i}(:,2);

        for a = 1:length(pk.widths{i})
                % initiate pdf window
                x{i}(:,a) = pk.locs{i}(a)-pk.widths{i}(a)*2:(pk.widths{i}(a)*2)/100:pk.locs{i}(a)+pk.widths{i}(a)*2;
                
                amp = pk.pks{i}(a)*0.97
                center = pk.locs{i}(a);
                sigma = pk.optimal{i}(a);
                
                temp = normpdf(xx{i},center,sigma);
                temp = temp./max(temp)*amp;

                yy{i} = yy{i} + temp;

                % integrate area under gaussian by trapezoids multiply by weight
                pk.integration{i}(a,:) = amp*sigma*sqrt(2*pi);
                pk.intcor{i}(a,:) = pk.integration{i}(a,:)*((meta.dil(i))/(meta.wt(i)));
                coreint.areas(i,a) = round(((trapz(xx{i},temp))*meta.dil(i))/(meta.wt(i)),2);
                coreint.rettimes(i,a) = round(pk.locs{i}(a),1);
        end
        removed_spectrum{i} = data.cor{i} - yy{i};
    else
       pk.integration{i} = NaN;
       pk.intcor{i} = NaN;
       pk.optimal{i} = NaN;
       x{i} = NaN;
       removed_spectrum{i} = NaN;
       yy{i} = NaN;
       xx{i} = NaN;
    end

    T{i} = table(pk.locs{i},pk.integration{i},pk.intcor{i},pk.pks{i},pk.optimal{i}',pk.proms{i});
    T{i}.Properties.VariableNames = {'Retention time','Area under gaussian','Area*dil/inj/wt','Peak height','Standard deviation','Peak prominence'};
    merged{i}(:,1) = xx{i};
    merged{i}(:,2) = yy{i};
end

fprintf("peaks integrated. \n")
end