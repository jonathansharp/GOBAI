% Create all gobai products
create_gobai_product('o2');
create_gobai_product('no3');
create_gobai_product('dic');

% Run the GOBAI creation pipeline for one mapped product
function create_gobai_product(product)

    % time script execution
    t_whole_script = tic;

    %% set configuration parameters
    product = validatestring(product,{'o2','no3','dic'},mfilename, 'product');
    cfg = product_config(product);
    param_props = param_config(product);
    [fpaths,param_props] = path_config(cfg.base_grid,product,param_props);

    %% create RFROM climatology if needed
    if cfg.make_rfrom_climatology
        RFROM_climatology_temp(cfg.rfrom_ver,cfg.start_year,cfg.end_year);
        RFROM_climatology_sal(cfg.rfrom_ver,cfg.start_year,cfg.end_year);
    end

    %% load observational data
    acquire_snapshot_data(param_props,cfg.data_modes,cfg.float_file_ext,cfg.snap_date);
    acquire_glodap_data(param_props,cfg.glodap_vrs,cfg.glodap_dir,cfg.start_year);
    if cfg.osd == 1 || cfg.ctd == 1
        acquire_wod_data(param_props,cfg.glodap_vrs,cfg.start_year,...
            cfg.osd,cfg.ctd,cfg.num_workers);
    end

    %% adjust observational data
    if cfg.flt == 1 || cfg.ctd == 1
        switch product
            case 'o2'
                adjust_o2_data(param_props,cfg.float_file_ext,cfg.glodap_vrs,...
                    cfg.snap_date,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
            case 'no3'
                adjust_no3_data(param_props,fpaths,cfg.float_file_ext,cfg.glodap_vrs,...
                    cfg.snap_date,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
            case 'dic'
                adjust_dic_data(param_props,fpaths,cfg.float_file_ext,cfg.glodap_vrs,...
                    cfg.snap_date,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
        end
    end

    %% display, combine, and plot observational data
    display_data(param_props,cfg.float_file_ext,cfg.glodap_vrs,...
        cfg.start_year,cfg.snap_date,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
    combine_data(param_props,cfg.float_file_ext,...
        cfg.glodap_vrs,cfg.snap_date,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
    plot_data_hist(param_props,cfg.file_date,cfg.float_file_ext,...
        cfg.flt,cfg.gld,cfg.osd,cfg.ctd,cfg.start_year);

    %% Create time-varying clusters and assign data points
    gmm_clustering(param_props,fpaths,cfg.base_grid,cfg.start_year,...
        cfg.end_year,cfg.snap_date,cfg.float_file_ext,cfg.clust_vars,cfg.num_clusters,...
        cfg.num_workers,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
    assign_data_to_clusters(param_props,cfg.base_grid,cfg.snap_date,...
        cfg.float_file_ext,cfg.clust_vars,cfg.num_clusters,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
    plot_data_by_cluster(param_props,cfg.base_grid,cfg.file_date,cfg.float_file_ext,...
        cfg.num_clusters,cfg.num_workers,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
    kfold_split_data(param_props,cfg.file_date,cfg.float_file_ext,...
        cfg.num_clusters,cfg.num_folds,cfg.thresh,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);

    % %% Train and predict the GOBAI product
    % train_gobai('FFNN',param_props,cfg.base_grid,cfg.file_date,cfg.float_file_ext,...
    %     cfg.num_clusters,cfg.variables,cfg.thresh,cfg.num_workers,cfg.snap_date,...
    %     cfg.flt,cfg.gld,cfg.osd,cfg.ctd,'reduce_data',cfg.data_per_kfold,...
    %     'train_ratio',cfg.train_ratio,'val_ratio',cfg.val_ratio,...
    %     'test_ratio',cfg.test_ratio,'num_folds',cfg.num_folds);
    % train_gobai('FFNN',param_props,cfg.base_grid,cfg.file_date,cfg.float_file_ext,...
    %     cfg.num_clusters,cfg.variables,cfg.thresh,cfg.num_workers,cfg.snap_date,...
    %     cfg.flt,cfg.gld,cfg.osd,cfg.ctd,'reduce_data',cfg.data_per,...
    %     'train_ratio',cfg.train_ratio,'val_ratio',cfg.val_ratio,...
    %     'test_ratio',cfg.test_ratio);

    % %% predict the GOBAI product and plot the results
    % predict_gobai('FFNN',param_props,fpaths,cfg.base_grid,cfg.rfrom_ver,...
    %     cfg.file_date,cfg.float_file_ext,cfg.num_clusters,cfg.variables,cfg.thresh,...
    %     cfg.num_workers,cfg.clust_vars,cfg.start_year,cfg.end_year,cfg.snap_date,...
    %     cfg.flt,cfg.gld,cfg.osd,cfg.ctd,'train_ratio',cfg.train_ratio,...
    %     'val_ratio',cfg.val_ratio,'test_ratio',cfg.test_ratio,...
    %     'reduce_data',cfg.data_per);
    % plot_gobai_animation(param_props,fpaths,cfg.base_grid,cfg.num_clusters,'FFNN',...
    %     cfg.file_date,cfg.float_file_ext,cfg.num_workers,cfg.flt,cfg.gld,cfg.osd,cfg.ctd,cfg.snap_date,...
    %     'train_ratio',cfg.train_ratio,'val_ratio',cfg.val_ratio,...
    %     'test_ratio',cfg.test_ratio);

    %% run OSSEs
    for osse_num_clusters = cfg.osse_clusters
        run_osse(fpaths,cfg.model_types,cfg.model_folders,cfg.realizations,cfg.grid_labels,...
            cfg.grid_types,param_props,cfg.base_grid,cfg.file_date,cfg.snap_date,cfg.glodap_vrs,...
            cfg.float_file_ext,cfg.start_year,cfg.end_year,osse_num_clusters,cfg.variables,...
            cfg.clust_vars,cfg.train_ratio,cfg.val_ratio,cfg.test_ratio,cfg.thresh,cfg.data_per_osse,...
            cfg.num_workers,cfg.num_workers,cfg.flt,cfg.gld,cfg.osd,cfg.ctd);
    end

    toc(t_whole_script)

end

% Run k-fold cross-validation for a given product
% function run_kfold_cv(product)

% product = validatestring(product, {'o2', 'no3', 'dic'}, ...
%     mfilename, 'product');
% cfg = product_config(product);
% t_whole_script = tic;

% end