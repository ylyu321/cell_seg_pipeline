%% Configure one run from the repository root
cfg=pipeline_config('test','test_v1');

%% Step 0   Membrane preprocessing
root=run_pipeline(cfg,0);

%% Step 1   Cellpose on both channels
run_pipeline(cfg,1);

%% Step 2   Fuse the three views
run_pipeline(cfg,2);

%% Step 3   Merge fragments and fill short gaps
run_pipeline(cfg,3);

%% Step 4   Nuclear assignments
run_pipeline(cfg,4);

%% Step 5   Constrained watershed
run_pipeline(cfg,5);

%% Step 6   Membrane regularization
run_pipeline(cfg,6);

%% Step 7   Protrusion removal
run_pipeline(cfg,7);

%% Step 8   Display meshes
run_pipeline(cfg,8);

%% Step 9   Quality control
root=run_pipeline(cfg,9);

%% Interactive review
browse_pipeline_cells(root);
review_surfaces(root);
