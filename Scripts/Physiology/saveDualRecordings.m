NEVName = 'C:\Users\ngc14\Desktop\TODO-Spike_Sort\Skipper\resorted\Skipper_2023_05_26_0001_resorted-01.nev';
siteNum = 239;
NEV = openNEV(NEVName, 'nosave', 'nomat');
chInds = ~cellfun(@isempty,{NEV.ElectrodesInfo.ConnectorBank});
fe = unique([NEV.ElectrodesInfo(chInds).ConnectorBank]);
for f = 1:length(fe)
    splitNEV = NEV;
    splitNEV.ElectrodesInfo = splitNEV.ElectrodesInfo(chInds);
    splitNEV.MetaTags.ChannelID = [splitNEV.ElectrodesInfo([splitNEV.ElectrodesInfo.ConnectorBank]==fe(f)).ElectrodeID];
    unwantedChannels = setdiff(unique([splitNEV.ElectrodesInfo.ElectrodeID]), splitNEV.MetaTags.ChannelID);
    % remove unwantedChannel data
    splitNEV.ElectrodesInfo(ismember([splitNEV.ElectrodesInfo.ElectrodeID],unwantedChannels)) = [];
    for idx = 1:length(unwantedChannels)
        splitNEV.Data.Spikes.Waveform(:, splitNEV.Data.Spikes.Electrode == unwantedChannels(idx)) = [];
        splitNEV.Data.Spikes.Unit(splitNEV.Data.Spikes.Electrode == unwantedChannels(idx)) = [];
        splitNEV.Data.Spikes.TimeStamp(splitNEV.Data.Spikes.Electrode == unwantedChannels(idx)) = [];
        splitNEV.Data.Spikes.Electrode(splitNEV.Data.Spikes.Electrode == unwantedChannels(idx)) = [];
    end
    [~,si] = sort(splitNEV.Data.Spikes.TimeStamp);
    splitNEV.Data.Spikes.Waveform = splitNEV.Data.Spikes.Waveform(:,si); 
    splitNEV.Data.Spikes.Unit = splitNEV.Data.Spikes.Unit(si);
    splitNEV.Data.Spikes.TimeStamp = splitNEV.Data.Spikes.TimeStamp(si);
    splitNEV.Data.Spikes.Electrode = splitNEV.Data.Spikes.Electrode(si);
    saveNEV(splitNEV,[NEVName(1:end-16),'_Site_',num2str(siteNum+(f-1)),'-sorted.nev'],'noreport');
end
fclose('all');