clear
clc
close all
CodeFolder = pwd;
addpath(CodeFolder)

cd ..
MainFolder = pwd;

for groupi = 1:2
    groupname = {'ACL','Healthy'};
    if groupi ==1
        n = 10;
        start = 7;
        emgn = 16;
        EMG_name = {'LGMAX','LGMED','LRF','LVL','LVM','LBF','LST','LGAS','RGMAX','RGMED','RRF','RVL','RVM','RBF','RST','RGAS'};

    else
        n=13;
        start = 7;
        emgn = 8;
        EMG_name = {'GMAX','GMED','RF','VL','VM','BF','ST','GAS'};

    end
    for subjecti = 1:n%start:n  %%number of subjects
        for conditioni = 1:4
            conditions = {'NO','GRF', 'COP', 'GRFCOP'};
            
            for triali = 1:3 %%number of trials
                
                Data = [];
                envelope = [];
                MVIC_data = [];
                envelope_norm = [];
                rec_signal = [];
                
                filename = char(strcat(MainFolder,'\EMGdata_nospike\',groupname(groupi),'\S',num2str(subjecti),...
                    '\',conditions(conditioni),'\',num2str(triali),'.xlsx'));
                Data = importdata(filename);
                Data = Data.data;
                %         MVIC_resultFolder = char(strcat(MainFolder,'\MVIC_result\',groupname(groupi),'\S',num2str(subjecti)));
                %         filename = strcat(MVIC_resultFolder, '\MVIC.xlsx');
                
                %% Remove any DC offset. Important!
                Data = detrend(Data);
                
                L = length(Data);
%                 figure(1)
                for datai = 1:emgn
%                     subplot(4,4,datai)
%                     plot(Data(:,datai))
%                     grid
                end
                
                %% FFT to find cutoff frequencies for BP filter
                fs = 2000; %sampling frequency
                %frequency resolution = fs/L;
                %frequency range for FFT
                %FFT frequency range is defined as frequency resolution from -
                %to 1/2 data length
                f = fs*(0:(L/2))/L;
%                 figure(2)
                for emgi = 1:emgn
                    p1 = fft(Data(:,emgi));
                    p1 = abs(p1/L);
                    p1 = p1(1:L/2+1);
                    p1(2:end-1) = 2*p1(2:end-1);
%                     subplot(4,4,emgi)
%                     plot(f,p1)
%                     grid
                end
                
                %% BP filter
                fnyq = fs/2;
                fcuthigh = 10;
                fcutlow = 450;
%                  fcuthigh = 30;
%                  fcutlow = 300;

                %4th order butterworth BP filter
                [b,a] = butter(4,[fcuthigh, fcutlow]/fnyq,'bandpass');
                
                for emgi = 1:emgn
                    Data(:,emgn) = filtfilt(b,a,Data(:,emgn));
                end
                %% Full wave rectification
                rec_signal = zeros(length(Data),emgn);
                for emgi = 1:emgn
                    rec_signal(:,emgi) = abs(Data(:,emgi));
                end
                %% Plotting signal after BP filter and rectification
%                 figure(3)
                
                for emgi = 1:emgn
                    subplot(4,4,emgi);
%                      rec_signal(:,emgi) = hampel(rec_signal(:,emgi),3);
                    %For methods 'mean' and 'movmean', the detection threshold factor replaces the number of standard deviations from the mean, which is 3 by default.
%                     plot(rec_signal(:,emgi));

%                     rec_signal(:,emgi) = filloutliers(rec_signal(:,emgi),'center','mean','ThresholdFactor',5);
%                     plot(rec_signal(:,emgi));
%                     grid
                end
                %         pause;
                %% RMS envelope (moving average) = mean power of signal
                window = 1000;
                envolope = zeros(L,emgn);
%                 figure(5)
                for emgi = 1:emgn
                    envelope(:,emgi) = sqrt(movmean((rec_signal(:,emgi).^2),window));
%                     subplot(4,4,emgi)
%                     plot(envelope(:,emgi))
                    MVIC(emgi) = mean(envelope(:,emgi));
                end
                disp(subjecti)
                %         pause;
                %% MVIC normalized RMS envolpe
                %MVIC data
                MVIC_resultFolder = char(strcat(MainFolder,'\MVIC_result\',groupname(groupi),'\S',num2str(subjecti)));
                filename = strcat(MVIC_resultFolder, '\MVIC.xlsx');
                MVIC_data = [];
                MVIC_data = importdata(filename);
                envelope_norm = envelope./MVIC_data;
                %DYNAMIC Maximum ACTIVATION is greater than 1
                Index = find(envelope_norm>1); % find EMG channel that exceeds 1
                [rows, columns] = ind2sub(size(envelope_norm), Index);% convert linear indices to subscripts
                columns = unique(columns);% get column indices that exceeds 1
                
                for coli = 1: length(columns)
                max_activation = max(envelope_norm(:,columns(coli)));% get max activation values
                envelope_norm(:,columns(coli)) = envelope_norm(:,columns(coli))./max_activation;% devide by max activation values to normalize
                end
                for emgi = 1:emgn
%                     subplot(4,4,emgi)
%                     plot(envelope_norm(:,emgi))
                end
               
                MVIC(emgi) = mean(envelope(:,emgi));
                EMGnormFolder = char(strcat(MainFolder,'\EMGdata_norm_nospike\',groupname(groupi),'\S',num2str(subjecti),'\',conditions(conditioni)));
                mkdir(EMGnormFolder)
                EMGnormFileName = strcat(EMGnormFolder,'\',num2str(triali),'.xlsx');
                T1 = EMG_name;
                writecell(T1,EMGnormFileName)
                writematrix(envelope_norm,EMGnormFileName,'writemode','append')
   
            end
            
        end
        
        
        
    end
end




cd(CodeFolder)