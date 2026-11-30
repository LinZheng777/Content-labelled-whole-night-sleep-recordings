function write_deviance_txt(outFile, dev_stage, dev_phase, dev_history)
    fid = fopen(outFile, 'w');
    fprintf(fid, 'Deviance Explained (%%)\n');
    fprintf(fid, 'Stage\t%.4f\n', dev_stage);
    fprintf(fid, 'Phase\t%.4f\n', dev_phase);
    fprintf(fid, 'History\t%.4f\n', dev_history);
    fclose(fid);
end