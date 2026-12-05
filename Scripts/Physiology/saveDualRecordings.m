sessionDate = '2023_08_04';%2023_06_02
siteNum = 290;%244
NEVName = ['C:\Users\ngc14\Desktop\TODO-Spike_Sort\Skipper\resorted\Skipper_',sessionDate,'_0001_resorted-01.nev'];
NEV = openNEV(NEVName, 'nosave', 'nomat');
fe = unique([NEV.ElectrodesInfo.ConnectorBank]);
for f = 1:length(fe)
    splitNEV = NEV;
    splitNEV.ElectrodesInfo = splitNEV.ElectrodesInfo(~cellfun(@isempty,{NEV.ElectrodesInfo.ConnectorBank}));
    unwantedChannels = setdiff([splitNEV.ElectrodesInfo.ElectrodeID], ...
        [splitNEV.ElectrodesInfo([splitNEV.ElectrodesInfo.ConnectorBank]==fe(f)).ElectrodeID]);
    % remove unwantedChannel data
    splitNEV.ElectrodesInfo(ismember([splitNEV.ElectrodesInfo.ElectrodeID],unwantedChannels)) = [];
    splitNEV.MetaTags.ChannelID = [splitNEV.ElectrodesInfo.ElectrodeID];
    badSpk = ismember(splitNEV.Data.Spikes.Electrode, unwantedChannels);
    splitNEV.Data.Spikes.Waveform(:,badSpk) = [];
    splitNEV.Data.Spikes.Unit(badSpk) = [];
    splitNEV.Data.Spikes.TimeStamp(badSpk) = [];
    splitNEV.Data.Spikes.Electrode(badSpk) = [];
    [~,si] = sort(splitNEV.Data.Spikes.TimeStamp);
    splitNEV.Data.Spikes.Waveform = splitNEV.Data.Spikes.Waveform(:,si);
    splitNEV.Data.Spikes.Unit = splitNEV.Data.Spikes.Unit(si);
    splitNEV.Data.Spikes.TimeStamp = splitNEV.Data.Spikes.TimeStamp(si);
    splitNEV.Data.Spikes.Electrode = splitNEV.Data.Spikes.Electrode(si);
    fields = fieldnames(splitNEV.Data);
    splitNEV.MetaTags.PacketCount = sum(structfun(@(a) numel(a.TimeStamp),rmfield(splitNEV.Data,fields(structfun(@isempty,splitNEV.Data)))));
    newFile = replace(NEVName,'_resorted-01.nev',['_Site_',num2str(siteNum+(f-1)),'-sorted.nev']);
    saveNEV(splitNEV,newFile);
    movefile(newFile,['S:\Lab\Skipper\All Data\Skipper_',sessionDate,'\Physiology\']);
    Spike_SortRawData(sessionDate,'Skipper');
    labelSingleUnits(sessionDate,'Skipper');
    movefile(['S:\Lab\Skipper\All Data\Skipper_',sessionDate,'\Physiology\Results\*.mat'],...
        ['S:\Lab\Skipper\All Data\Skipper_',sessionDate,'\Physiology\Results\Site_',num2str(siteNum+(f-1))]);
end
fclose('all');

