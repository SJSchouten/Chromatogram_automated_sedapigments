clear
close all

nrsample = 54
outputdir = 'D:\Research Projects\RPs\2022_ChromatogramAutomation\03_Code\Matlab\RUNS\HL4'
inputdir1 = 'D:\Research Projects\RPs\2022_ChromatogramAutomation\03_Code\Matlab\PREP\HL4.seq'
inputdir2 = 'D:\Research Projects\RPs\2022_ChromatogramAutomation\03_Code\Matlab\PREP\HL4VIS2.seq'
cd(outputdir)

parent = pwd

for k = 1:nrsample
    mkdir(fullfile(pwd, sprintf('INJ_%02d',k)))
end

cd(inputdir1)
files = dir('*.txt');

% Order the samples
for k = 1:nrsample
    orderstrings{k} = split(files(k).name,".")
    files(k).nr = str2num(orderstrings{k}{1})
end
[~, idx] = sort([files.nr]);   % ascending
files = files(idx);

% Placing files in the correct folder
for k = 1:nrsample
    old = fullfile(files(k).folder, files(k).name);
    tab = readtable(fullfile(files(k).folder, files(k).name))
    newtab = tab(:,[1,3])
    new = fullfile(outputdir,sprintf('INJ_%02d',k), sprintf('Signal_1.txt'));
    writetable(newtab,new)
end
clear old new k idx files


cd(inputdir2)
files = dir('*.txt');

% Sorting the file order
for k = 1:nrsample
    orderstrings{k} = split(files(k).name,".")
    files(k).nr = str2num(orderstrings{k}{1})
end
[~, idx] = sort([files.nr]);   % ascending
files = files(idx);

% Placing files in the correct folder
for k = 1:nrsample
    old = fullfile(files(k).folder, files(k).name);
    tab = readtable(fullfile(files(k).folder, files(k).name))
    newtab = tab(:,[1,3])
    new = fullfile(outputdir,sprintf('INJ_%02d',k), sprintf('Signal_2.txt'));
    writetable(newtab,new)
end

%explorative
data = readmatrix("Signal_2.txt")
data2 = readmatrix("Signal_1.txt")
figure,plot(data(:,1),data(:,2)), hold on, plot(data2(:,1),data2(:,2))

xlabel('Wavelength (nm)');
ylabel('Intensity');
title('Signal Comparison');
legend('Signal 2', 'Signal 1');
grid on;



