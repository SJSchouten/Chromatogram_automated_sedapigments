% S.J.Schouten 14-10-2022
% Contact via whatsapp in case of emergency: +31645685089
% This scripts integrates peaks of the HPLC data from the Agilent machine
% by gaussian fitting in a brute force alternation.
% Updates:
% 14-10-2022 (header text)
% double integration procedure
% 

clear
close all

pk.minwidth = 0.1; % increase if you have wider peaks
pk.minpromi = 0.7; % required peak prominence put 0 if you want it determined as the default (2 * mean of the max blank levels); this reduces with 20% every optimization.
nr.peakclearance = 0.7; % use a lower number (min 0.2) if peaks are very well isolated; use a higher number (max 0.8) with very overlapping peaks
nr.optimazations = 2; % this number is often equal to the maximum number of overlapping substances (can be  1,2,3) in the chromatogram, when having max 2 pigments overlapping iterates the script twice, first taking the major peak then the minor.
pk.iterations = 150; % The higher the number the lower the baseline, the lower the number (min 100) the higher the baseline
nr.chromcut = [4,70]; % cutting off the front and back end of the chromatogram
nr.bands = 2; % number of wavelengths considerred and respective names of those
names.signal = {' DAD_{460}',' DAD_{665}'}; % specify the names of spectral bands
signal = 1
desired_output = 'Y'; % specify if output is desired

% Specify the paths to the metadata
meta.path = 'D:\Research Projects\RPs\2022_ChromatogramAutomation\03_Code\Matlab\RUNS\HL4\Sample_info.xlsx';

% To the data folders
meta.direct = 'D:\Research Projects\RPs\2022_ChromatogramAutomation\03_Code\Matlab\RUNS\HL4';

% Set parent directory (where functions and script is stored)
cd 'D:\Research Projects\RPs\2022_ChromatogramAutomation\03_Code\Matlab'
meta.locs = dir(meta.direct);
meta.directout = fullfile(meta.direct,append("output",names.signal(signal)));
mkdir(meta.directout)

% Extract information
names.inj = {meta.locs.name};
names.inj = names.inj([meta.locs.isdir]);
names.inj = names.inj(~matches(names.inj,[{'.'},{'..'}]));

% Class the data according to boolean operator in metadata
meta.info = readtable(meta.path);
index.blanks = find(meta.info.Blank_2_1_0_ == 1);
nr.blanks = length(index.blanks);
index.samples = find(meta.info.Blank_2_1_0_ == 0);
nr.samples = length(index.samples);
index.standards = find(meta.info.Blank_2_1_0_ == 2);
nr.standards = length(index.standards);

% Extract sample names
names.sample = meta.info.InjectionNumber(index.samples);
names.blank = meta.info.InjectionNumber(index.blanks);

% Extract weight, depth and dilution data
meta.wt = meta.info.WetWeight_g_(index.samples);
meta.dt = meta.info.Depth_cm_(index.samples);
meta.dil = meta.info.Dilution_ml_(index.samples)./meta.info.Injection_ml_(index.samples);

% Check wether the length of meta data matches the number of injections
if length(meta.wt) ~= nr.samples; disp('Weights are not compatible with number of samples '); end


%% ----------------
% Data exploration
% -----------------

% Reading the data of the samples
data.dat = cell(nr.samples+1,3);

for j = 1:nr.samples
    for a = 1:nr.bands
        meta.files(a) = append("\Signal_",num2str(a),'.txt');
        data.dat(1,a+1) = {append(meta.files(a),names.signal(a))};
        data.dat(j+1,1) = names.sample(j);
        data.dat{j+1,a+1} = readmatrix(fullfile(meta.direct,[append(names.sample(j),meta.files(a))]));
    end
end

data.blk = cell(nr.blanks+1,3);
% Reading data of the blanks
for j = 1:nr.blanks
    for a = 1:nr.bands
        meta.filesblk(a) = append("\Signal_",num2str(a),'.txt');
        data.blk(1,a+1) = {append(meta.filesblk(a),names.signal(a))};
        data.blk(j+1,1) = names.blank(j);
        data.blk{j+1,a+1} = readmatrix(fullfile(meta.direct,[append(names.blank(j),meta.filesblk(a))]));
    end
end

% Sorting the samples to their depth
sortwind(:,1) = 1:nr.samples; sortwind(:,2) = meta.dt;sortwind(:,3) = meta.wt;
sortedwind = sortrows(sortwind,2);
data.sorted(1,:) = data.dat(1,:);
for m = 1:length(sortedwind)
    data.sorted(m+1,:) = data.dat(sortedwind(m,1)+1,:);
end 
data.dat = data.sorted;
meta.wt = sortedwind(:,3);
meta.dt = sortedwind(:,2);

% Pre-allocate looped parameters
bound = cell(nr.samples,1);

for j = 1:nr.samples
    for a = 1:nr.bands
        [~ ,bound{j}(:,1)] = min(abs(data.dat{j+1,a+1}(:,1)-nr.chromcut(1)));
        [~ ,bound{j}(:,2)] = min(abs(data.dat{j+1,a+1}(:,1)-nr.chromcut(2)));
        data.cut{j,a} = data.dat{j+1,a+1}((bound{j}(1):bound{j}(2)),:);
        if j<=nr.blanks; data.blkcut{j,a} = data.blk{j+1,a+1}((bound{j}(1):bound{j}(2)),:); end
    end 
end

% Clear temporary variables
clear a i j vale vals bound m sortedwind sortwind

%% ----------------
% Baseline removal
% -----------------

u = nr.samples; h = waitbar(0,'please wait ...');

f1 = cell(nr.samples,1);
blk = zeros(nr.blanks,nr.bands);
blkmeans = zeros(nr.blanks,nr.bands);
data.corrected = cell(nr.samples,nr.bands);
data.base = cell(nr.samples,nr.bands);
data.cor = cell(nr.samples,1);

data.blkcor = cell(nr.blanks,1);
data.baseblk = cell(nr.blanks,nr.bands);

for j = 1:nr.samples
if desired_output == 'Y'; f1{j} = figure; end
% f1{j}.Position = [128,260,1720,797];
    for a = 1:nr.bands
        % Uses a Strav-gol lowpass filter to cut out low freqency
        % oscillations uses baseline.m and peak_stripping.m
        [data.base{j,a}, data.corrected{j,a}]=baseline(data.cut{j,a}(:,2),pk.iterations);
        if j<=nr.blanks; [data.baseblk{j,a}, data.blkcor{j,a}]=baseline(data.blkcut{j,a}(:,2),pk.iterations); end
        % Plot the data
        if desired_output == 'Y'
        subplot(2,nr.bands/2,a),
        bar(data.cut{j,a}(:,1),data.corrected{j,a},'g');
        title(append(data.dat{j+1,1},names.signal(a)));xlabel('Time (min)');ylabel('Signal');
        xlim(nr.chromcut);
        grid; if a < 2; legend(data.dat{j,1},'rawdata','baseline'); end
        hold on,
        plot(data.cut{j,a}(:,1),data.cut{j,a}(:,2),'b:',data.cut{j,a}(:,1),data.base{j,a},'r-','LineWidth',1.5)
        end 
    end
    % Transfer data to matrix for further analysis
    data.cor{j} = cell2mat(data.corrected(j,:));
    if desired_output == 'Y'
    saveas(f1{j},fullfile(meta.directout,append('correctionfigure_',data.dat{j+1,1},'.png')));

    % Preventing too much pop-up windows
    if mod(j,10) == 0
        close all
    end
    end
    pause(0.02);
    waitbar(j/u, h, sprintf("Baselined Sample %d of %d",j,u));
end

% Select a signal for running
for j = 1:nr.samples; data.cor{j} = data.cor{j}(:,signal); end
for j = 1:nr.blanks 
    data.blkcors{j} = data.blkcor{j,signal}; 
    % data.blkcors{j} = cell2mat(data.blkcors(j));
    blk(j,:) = max(data.blkcors{j});
    blkmeans(j,:) = mean(data.blkcor{j});
end 

pk.blkthreshold = mean(blk);
pk.blkthreshold = pk.blkthreshold(1);
pk.blkmean = mean(blkmeans);

clear blk blkmeans a j f1

close(h)

% Handling the peaks

if desired_output == "N"

    % first iteration
    for i = 1:nr.samples
    input{i}(:,1) = data.cut{i}(:,1);
    input{i}(:,2) = data.cor{i};
    artificial{i}(:,1) = data.cut{i}(:,1);
    artificial{i}(:,2) = zeros(size(data.cut{i}(:,1)));
    end
    iteration = 1
    [first.table,first.peaks,first.coreint,first.rem_spec,first.merged]=chromstrip(input,artificial,nr,pk,meta,data,iteration)
    
    % seccond iteration
    for i = 1:nr.samples
    input{i}(:,1) = data.cut{i}(:,1);
    input{i}(:,2) = first.rem_spec{i};
    artificial{i} = first.merged{i};
    end
    pk.minpromi = 0.5 * pk.minpromi
    iteration = 2
    [sec.table,sec.peaks,sec.coreint,sec.rem_spec,sec.merged]=chromstrip(input,artificial,nr,pk,meta,data,iteration)
    
    % third iteration
    for i = 1:nr.samples
    input{i}(:,1) = data.cut{i}(:,1);
    input{i}(:,2) = sec.rem_spec{i};
    artificial{i} = sec.merged{i};
    end
    pk.minpromi = 1*pk.blkmean(1)
    iteration = 3
    [third.table,third.peaks,third.coreint,third.rem_spec,third.merged]=chromstrip(input,artificial,nr,pk,meta,data,iteration)

elseif desired_output == "Y"

    % First iteration
    for i = 1:nr.samples
    input{i}(:,1) = data.cut{i}(:,1);
    input{i}(:,2) = data.cor{i};
    artificial{i}(:,1) = data.cut{i}(:,1);
    artificial{i}(:,2) = zeros(size(data.cut{i}(:,1)));
    end
    iteration = 1
    [first.table,first.peaks,first.coreint,first.rem_spec,first.merged]=chromstrip_wfig(input,artificial,nr,meta,pk,data,iteration)
    
    % Seccond iteration
    for i = 1:nr.samples
    input{i}(:,1) = data.cut{i}(:,1);
    input{i}(:,2) = first.rem_spec{i};
    artificial{i} = first.merged{i};
    end
    iteration = 2
    pk.minpromi = 0.5 * pk.minpromi
    [sec.table,sec.peaks,sec.coreint,sec.rem_spec,sec.merged]=chromstrip_wfig(input,artificial,nr,meta,pk,data,iteration)
    
    % Third iteration
    for i = 1:nr.samples
    input{i}(:,1) = data.cut{i}(:,1);
    input{i}(:,2) = sec.rem_spec{i};
    artificial{i} = sec.merged{i};
    end
    iteration = 3
    pk.minpromi = 1.1*pk.blkthreshold(1)
    [third.table,third.peaks,third.coreint,third.rem_spec,third.merged]=chromstrip_wfig(input,artificial,nr,meta,pk,data,iteration)

else

    fprintf("Provide desired output. \n")

end

% Display fit result for desired sample

m = 25

figure,subplot(2,1,2)
for i = 1:nr.samples
    Table_all{i} = vertcat([first.table{i};sec.table{i};third.table{i}]);
    Table_all{i} = sortrows(Table_all{i},"Retention time","ascend"); 

    chromatogram_RMSE(i) = sqrt(mean((third.rem_spec{i}.^2)))
    chromatogram_RMSE_pct(i) = (chromatogram_RMSE(i)/(max(data.cor{i})-min(data.cor{i})))*100

    for a = 1:height(Table_all{i})
        xx{i} = data.cut{i}(:,1);
        amp = Table_all{i}.("Peak height")(a)*0.97;
        center = Table_all{i}.("Retention time")(a);
        sigma = Table_all{i}.("Standard deviation")(a);
                
        temp = normpdf(xx{i},center,sigma);
        temp = temp./max(temp)*amp;
        if i == m;hold on, plot(xx{m},temp,'-');end
    end
end

hold on, plot(data.cut{m}(:,1),third.merged{m}(:,2),"Color","black","LineStyle",":")
hold on, plot([nr.chromcut],[pk.blkthreshold,pk.blkthreshold],'Color','red','LineStyle','--');

set(gca,"FontName","Bahnschrift","FontSize",16,"LineWidth",2);
box off;
xlabel('Retention time (min)'); ylabel('Max absorbance');xlim(nr.chromcut);
title(data.dat(m+1,1));set(gca,'XminorTick','on','Color','none','YAxisLocation','left','TickDir','out');

% subplot(2,1,2), plot(data.cut{m}(:,1),third.rem_spec{m}),hold on, plot(data.cut{m}(:,1),third.merged{m}(:,2))
% hold on, plot(data.cut{m}(:,1),data.cor{m},"Color",'white')
% hold on, line([0,71],[-pk.blkthreshold,-pk.blkthreshold],'Color','red','LineStyle','--');
% hold on, line([0,71],[pk.blkthreshold,pk.blkthreshold],'Color','red','LineStyle','--');
% title(data.dat(m+1,1));xlabel('Time (min)');ylabel('Max absorbance');xlim(nr.chromcut);grid;

subplot(2,1,1), bar(data.cut{m}(:,1),third.rem_spec{m},'k'),hold on, plot(data.cut{m}(:,1),third.merged{m}(:,2)+data.base{m,signal},'r')
hold on, plot(data.cut{m}(:,1),data.cor{m}+data.base{m,signal},"Color",'black')

% y=data.base{m,1}+pk.blkmean(1);                                           % Filling data
% y2=data.base{m,1}-pk.blkmean(1);
% x = data.cut{m}(:,1);                                                     % Create second curve
% X=[x',fliplr(x')];                                                        % Create continuous x value array for plotting
% Y=[y',fliplr(y2')];                                                       % Create y values for out and then back
% hold on,fill(X,Y,[0.5 0.2 0.1],"EdgeColor","none","FaceAlpha",0.4);       % Plot filled area
                
y_1 = data.base{m,signal}+pk.blkthreshold;                               
y_2 = data.base{m,signal}-pk.blkthreshold;
x = data.cut{m}(:,1);                                                       % Create second curve
X=[x',fliplr(x')];                                                          % Create continuous x value array for plotting
Y=[y_1',fliplr(y_2')];                                                      % Create y values for out and then back
hold on,fill(X,Y,[0.6 0.3 0.1],"EdgeColor","none","FaceAlpha",0.4);         % Plot filled area

set(gca,"FontName","Bahnschrift","FontSize",16,"LineWidth",2);
box off;
xlabel('Retention time (min)'); ylabel('Max absorbance');xlim(nr.chromcut);
title(data.dat(m+1,1)); set(gca,'XminorTick','on','XGrid','off','XColor','none','Color','none','YAxisLocation','left');

hold on, plot(data.cut{m}(:,1),data.base{m,signal},'Color','red','LineStyle','--');
% hold on, plot(data.cut{m}(:,1),data.base{m,1}+pk.blkthreshold,'Color','red','LineStyle','--');

for i = 1:nr.samples; 
    n(i) = min(Table_all{i}.("Retention time"));
    b(i) = max(Table_all{i}.("Retention time"));
end

clear comb comb_area comb_depth

comb = zeros(length([round(min(n)):0.2:round(max(b))]),nr.samples+1);
comb(:,1) = (round(min(n)):0.2:round(max(b)))';

comb_area = zeros(length(round(min(n)):0.2:round(max(b))),nr.samples+1);
comb_area(:,1) = (round(min(n)):0.2:round(max(b)))';

comb_depth = zeros(length([round(min(n)):0.2:round(max(b))]),nr.samples+1);
comb_depth(:,1) = (round(min(n)):0.2:round(max(b)))';

for i = 1:nr.samples 
    Table_all{i}.RET = round(Table_all{i}.("Retention time"),2);
    for c = 1:height(Table_all{i})
        [~,idx] = min(abs(comb(:,1)-Table_all{i}.("Retention time")(c)));
        if comb(idx,1+i) ~= 0
        comb(idx,1+i) = (comb(idx,1+i)+Table_all{i}.RET(c))/2; 
        else
        comb(idx,1+i) = Table_all{i}.RET(c); 
        end
        comb_area(idx,1+i) = comb_area(idx,1+i)+Table_all{i}.("Area under gaussian")(c);
        comb_depth(idx,1+i) = meta.dt(i);
    end
end

idx2 = find(or(sum(comb(:,2:end),2) == 0,isnan(sum(comb(:,2:end),2))));
comb(idx2,:) = [];
comb_area(idx2,:) = [];
comb_depth(idx2,:) = [];

figure,for l=1:length(comb_area);hold on,plot(ksdensity(comb(:,l)));end

f3 = figure
f3.Position = [128,260,1720,797];
[gri.xq,gri.yq] = meshgrid(nr.chromcut(1):0.1:nr.chromcut(2), min(meta.dt)-0.5:0.1:max(meta.dt)+0.5);
gri.vq = griddata(comb(:,2:end),comb_depth(:,2:end),comb_area(:,2:end),gri.xq,gri.yq,'nearest');
gri.C = log(gri.vq);
scatter3(comb(:,2:end),comb_depth(:,2:end),comb_area(:,2:end),20,"red","square")
hold on, mesh(gri.xq,gri.yq,gri.vq,gri.C);
xticks(nr.chromcut(1):1:nr.chromcut(2))
colormap("copper")
ylim([min(meta.dt)-0.5 max(meta.dt)+0.5])
cb = colorbar;
cb.Label.String = 'log(area)';
grid;

for j = 1:nr.samples
    writetable(Table_all{j},fullfile(meta.directout,append('03_Table',names.signal(signal),data.dat{j+1,1},'.txt')));
end
clear comb_area2

comb_area2 = [[0; meta.dt]';comb_area]; 
comb_2 = [[0; meta.dt]'; comb]
sum(comb_2 > 0,2)
comb_area2(comb_area2 == 0) = NaN 
mean(comb_area2,2,'omitnan')

writematrix(comb_area2,fullfile(meta.directout,append('01_Integrationdata',names.signal(signal),'.csv')))
writematrix(comb_2,fullfile(meta.directout,append('02_Rettimetable',names.signal(signal),'.csv')))

figure,griddata(comb(:,2:end),comb_depth(:,2:end),comb_area(:,2:end))

figure,
for m = 1:6
    if m<3
        subplot(2,1,1), plot(data.cut{2}(:,1),third.merged{2}(:,2),'g')
    elseif m>4
        subplot(2,1,1), plot(data.cut{m}(:,1),third.merged{m}(:,2),'r')
    else
        subplot(2,1,1), plot(data.cut{3}(:,1),third.merged{4}(:,2),'m')
    end
hold on,
end

figure, subplot(2,1,1), 
plot(data.cut{1}(:,1)+0.18,data.cor{1},'g'), hold on,
plot(data.cut{2}(:,1),data.cor{2},'g'), hold on,
plot(data.cut{5}(:,1),data.cor{5},'r'), hold on,
plot(data.cut{6}(:,1),data.cor{6},'r'), hold on,
plot(data.cut{3}(:,1)+0.19,data.cor{3},'m'), hold on,
plot(data.cut{4}(:,1),data.cor{4},'m')

hold on, plot([nr.chromcut],[pk.blkthreshold,pk.blkthreshold],'Color','red','LineStyle','--');

set(gca,"FontName","Bahnschrift","FontSize",16,"LineWidth",2);
box off;
xlabel('Retention time (min)'); ylabel('Max absorbance');xlim(nr.chromcut);
title(data.dat(m+1,1)); set(gca,'XminorTick','on','XGrid','off','XColor','none','Color','none','YAxisLocation','left');

subplot(2,1,2), 
plot(data.cut{7}(:,1)+0.1,data.cor{7},'g'), hold on,
plot(data.cut{8}(:,1),data.cor{8},'g'), hold on,
plot(data.cut{11}(:,1),data.cor{11},'r'), hold on,
plot(data.cut{12}(:,1),data.cor{12},'r'), hold on,
plot(data.cut{9}(:,1)+0.1,data.cor{9},'m'), hold on,
plot(data.cut{10}(:,1),data.cor{10},'m')

hold on, plot([nr.chromcut],[pk.blkthreshold,pk.blkthreshold],'Color','red','LineStyle','--');

set(gca,"FontName","Bahnschrift","FontSize",16,"LineWidth",2);
box off;
xlabel('Retention time (min)'); ylabel('Max absorbance');xlim(nr.chromcut);
title(data.dat(m+1,1)); set(gca,'XminorTick','on','XGrid','off','XColor','none','Color','none','YAxisLocation','left');