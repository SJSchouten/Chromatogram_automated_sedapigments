function [T,pk,coreint,removed_spectrum,merged]=chromstrip_wfig(input,artificial,nr,meta,pk,data,iteration)

for i = 1:nr.samples

    figure,
    % findpeaks function
    [pk.pks{i},pk.locs{i},pk.widths{i},pk.proms{i}] = findpeaks(input{i}(:,2),input{i}(:,1),'annotate','extents','MinPeakWidth',pk.minwidth, ...
        'WidthReference','halfheight','MinPeakProminence',pk.minpromi);
    % % findpeaks plotting
    subplot(3,1,2),findpeaks(input{i}(:,2),input{i}(:,1),'annotate','extents','MinPeakWidth',pk.minwidth, ...
        'WidthReference','halfheight','MinPeakProminence',pk.minpromi);
    % Now fill up samples without any peaks
    if isempty(pk.widths{i}) == 1
       pk.widths{i} = NaN;
       pk.locs{i} = NaN;
       pk.pks{i} = NaN;
       pk.proms{i} = NaN;
    end
    if mod(i,10) == 0
        close all
    end
end

fprintf('peaks determined. wait... \n')

% u = nr.samples; h = waitbar(0,'please wait ...');
close all
for i = 1:nr.samples  
    if ~isnan(pk.widths{i})
    if i<=10; figure, end
    for a = 1:length(pk.widths{i})
        
        % workspace for gaussians
        x{i}(:,a) = pk.locs{i}(a)-pk.widths{i}(a)*2:(pk.widths{i}(a)*2)/100:pk.locs{i}(a)+pk.widths{i}(a)*2;
        
        % list of possible sigmas
        lst = 0.05:0.01:0.30;
%         subplot(10,6,a),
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

            if i<10
            % plotting the sigmoids for the first 10 samples to check if
            % procedure is going well
            plot(xq,vq,'.-r'); hold on,plot(x{i}(:,a),ytm{z}(:,a)),
            xlabel('Time (min)');ylabel('Max Signal/gram');grid;xlim(nr.chromcut)
            end
        end
    end
    % optimizing MSE
    pk.optimal{i} = zm{i}-min(zm{i},[],1) == 0;
    pk.optimal{i} = sum(pk.optimal{i}.*lst');
    else
    pk.optimal{i} = NaN;
    x{i} = NaN;
    end
    % pause(0.02)
    % waitbar(i/u, h, sprintf("Step %d of %d",i,u))
end
% close(h)

clear lst vq xq cut_y cut_d ind1 ind2 indo x std i a z ytm zm

fprintf('Standard deviation determined. wiat... \n')

coreint.areas = nan(nr.samples,max(cellfun(@length,pk.locs)));
coreint.rettimes = nan(nr.samples,max(cellfun(@length,pk.locs)));

% ---------------
% Peak summaries
% ---------------

% u = nr.samples; h = waitbar(0,'Please wait ...');

for i = 1:nr.samples

    % Initiate figure and plot all dad signals (raw data)
    f3{i} = figure;

    % findpeaks plotting
    subplot(3,1,2),findpeaks(input{i}(:,2),input{i}(:,1),'annotate','extents','MinPeakWidth',pk.minwidth, ...
        'WidthReference','halfheight','MinPeakProminence',pk.minpromi);

    % naming the peaks with Retention times
    if isempty(pk.widths{i}) == 0; text(pk.locs{i}+.02,pk.pks{i},num2str(pk.locs{i})); end
    xlabel('Time (min)');ylabel('Max absorbance');xlim(nr.chromcut); hold on,

    % add significance lines to plot
    line([0,71],[pk.blkthreshold,pk.blkthreshold],'Color','red','LineStyle','--');
    line([0,71],[pk.blkmean(1),pk.blkmean(1)],'Color','red','LineStyle',':');
    % Tryout of the gaussian plotting with constant sigma for all peaks.
    if ~isnan(pk.widths{i})

        xx{i} = artificial{i}(:,1);
        yy{i} = artificial{i}(:,2);

        for a = 1:length(pk.widths{i})
                % initiate pdf window
                % x{i}(:,a) = pk.locs{i}(a)-pk.widths{i}(a)*2:(pk.widths{i}(a)*2)/100:pk.locs{i}(a)+pk.widths{i}(a)*2;
                
                % gauss = @(amp, center, sigma, x) amp .* exp(-((xx{i} - center)./sigma).^2);
                amp = pk.pks{i}(a)*0.97
                center = pk.locs{i}(a);
                sigma = pk.optimal{i}(a);
                
                temp = normpdf(xx{i},center,sigma);
                temp = temp./max(temp)*amp;

                yy{i} = yy{i} + temp;
                
                % integrate area under gaussian by trapezoids multiply by weight
                % (grams)
                pk.integration{i}(a,:) = amp*sigma*sqrt(2*pi);
                pk.intcor{i}(a,:) = pk.integration{i}(a,:)*((meta.dil(i))/(meta.wt(i)));
                coreint.areas(i,a) = round(((trapz(xx{i},temp))*meta.dil(i))/(meta.wt(i)),2);
                coreint.rettimes(i,a) = round(pk.locs{i}(a),1);
                % plot and name by area
                subplot(3,1,3), plot(xx{i},temp,':');
                % text(pk.locs{i}(a),pk.pks{i}(a)+0.2,num2str(pk.integration{i}(a)));
                hold on,
        end
        % plot(xx{i},yy{i},":"), hold on,
        removed_spectrum{i} = data.cor{i} - yy{i};
    else
       pk.integration{i} = NaN;
       pk.intcor{i} = NaN;
       pk.optimal{i} = NaN;
       % y{i} = NaN;
       % x{i} = NaN;
       removed_spectrum{i} = NaN;
       yy{i} = NaN;
       xx{i} = NaN;
    end

    if ~isnan(pk.widths{i})

        % % Adding significance lines to the plot
        hold on, plot(input{i}(:,1),input{i}(:,2),'Color','white','LineStyle','-');
        % 
        line([0,71],[pk.blkthreshold,pk.blkthreshold],'Color','red','LineStyle','--');
        line([0,71],[pk.blkmean(1),pk.blkmean(1)],'Color','red','LineStyle',':');
        xlim(nr.chromcut);
    
        subplot(3,1,1),plot(input{i}(:,1),input{i}(:,2),'b'), grid; xlim(nr.chromcut); ylabel('Max absorbance'); xlabel('Time (min)');
        hold on, plot(input{i}(:,1),removed_spectrum{i},'Color','white');hold on, plot(xx{i},yy{i},':r'); 
        if iteration > 1; hold on, plot(data.cut{i}(:,1),data.cor{i},'g'); end
        % 
        % Initiating calculation of significance levels by mean max and min of
        % differen dad in full chem blank sample
        line([0,71],[pk.blkthreshold,pk.blkthreshold],'Color','red','LineStyle','--');
        line([0,71],[pk.blkmean(1),pk.blkmean(1)],'Color','red','LineStyle',':');
    
        title(data.dat(i+1,1));xlabel('Time (min)');ylabel('Max absorbance');xlim(nr.chromcut);grid;
    end

    T{i} = table(pk.locs{i},pk.integration{i},pk.intcor{i},pk.pks{i},pk.optimal{i}',pk.proms{i});
    T{i}.Properties.VariableNames = {'Retention time','Area under gaussian','Area*dil/inj/wt','Peak height','Standard deviation','Peak prominence'};
    merged{i}(:,1) = xx{i};
    merged{i}(:,2) = yy{i};

    writetable(T{i},fullfile(meta.directout,append('Peak_integration_',num2str(iteration),'_',data.dat{i+1,1},'.txt')))

    saveas(f3{i},fullfile(meta.directout,append('integrationfigure_',num2str(iteration),'_',data.dat{i+1,1},'.png')))

    % % Preventing too much pop-up windows
    if mod(i,10) == 0
        close all
    end
    % pause(0.02)
    % waitbar(i/u, h, sprintf("Sample %d of %d",i,u))

    % T5{i} = sortrows([T3{i}; T4{i}],'Retention time','ascend')
end

% 
% 
% % close(h)
% 
% print('Third iteration done')
% 
% Table_merged
% Table_iteration
% pk3
% coreint3
% removed_spectrum

fprintf("peaks integrated. \n")

end

