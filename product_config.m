% Product-specific configuration parameters
function cfg = product_config(product)
    
    % set variables common to all products
    common_variables = {'latitude' 'lon_cos_1' 'lon_cos_2' 'pressure' ...
        'sigma' 'temperature_cns' 'salinity_abs' 'day_sin' 'day_cos' 'year'};
    
    % set time paramaeters
    cfg.start_year = 1993;
    cfg.end_year = year(datetime('today'));
    cfg.snap_date = double(string(datetime('today','Format','yyyyMM')-days(15)));
    cfg.file_date = char(datetime(floor(cfg.snap_date/1e2), ...
        mod(cfg.snap_date,1e2),1,'Format','MMM-yyyy'));

    % set GLODAP parameters
    cfg.glodap_vrs = 'v3';
    cfg.glodap_dir = '/fast1/GLODAP/';

    % set clustering parameters
    cfg.num_clusters = 20;
    cfg.clust_vars = {'temperature_cns' 'salinity_abs' 'pressure'};
    cfg.thresh = 0.05;

    % set training parameters
    cfg.num_folds = 5;
    cfg.train_ratio = 0.8;
    cfg.val_ratio = 0.1;
    cfg.test_ratio = 0.1;

    % set data reduction parameters
    cfg.data_per = 1;
    cfg.data_per_kfold = 0.2;
    cfg.data_per_osse = 0.01;

    % set base grid and RFROM version
    cfg.base_grid = 'RFROM';
    cfg.rfrom_ver = 'V2.3';

    % set extra parameters
    cfg.num_workers = 20;
    cfg.osse_clusters = (10:2:30)';

    % set model parameters for OSSEs
    cfg.model_types = {'GFDL-ESM4' 'CanESM5' 'IPSL-CM6A-LR' ...
        'ACCESS-ESM1-5' 'MPI-ESM1-2-LR'};
    cfg.model_folders = cfg.model_types;
    cfg.realizations = repmat({'r1i1p1f1'},1,numel(cfg.model_types));
    cfg.grid_labels = {'gr' 'gn' 'gn' 'gn' 'gn'};
    cfg.grid_types = {'regridded' 'native_grid' 'native_grid' ...
        'native_grid' 'native_grid'};

    % set product-specific parameters
    switch product
        case 'o2'
            cfg.data_modes = {'D' 'A'};
            cfg.float_file_ext = '_D_A';
            cfg.variables = common_variables;
            cfg.flt = 1;
            cfg.gld = 1;
            cfg.osd = 1;
            cfg.ctd = 1;
            cfg.make_rfrom_climatology = true;
        case 'no3'
            cfg.data_modes = {'D' 'A'};
            cfg.float_file_ext = '_D_A';
            cfg.variables = [common_variables {'o2'}];
            cfg.flt = 1;
            cfg.gld = 1;
            cfg.osd = 1;
            cfg.ctd = 0;
            cfg.make_rfrom_climatology = false;
        case 'dic'
            cfg.data_modes = {'D'};
            cfg.float_file_ext = '_D';
            cfg.variables = [common_variables {'o2' 'no3'}];
            cfg.flt = 1;
            cfg.gld = 1;
            cfg.osd = 0;
            cfg.ctd = 0;
            cfg.make_rfrom_climatology = false;
    end

end