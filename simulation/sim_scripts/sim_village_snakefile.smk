common_params = dict(
    DATA=config['MODEL'],
    DONORS=config['DONORS'],
    DG_ALL=config['DG_ALL'],
    PSG=config['PSG'],
    REPS=config['REPS'],
    ITER=config['ITER'],
    DG_OUTFAST=config['DG_OUTFAST'],
    DG_OUTSLOW=config['DG_OUTSLOW'],
    OUT_FAST=config['OUT_FAST'],
    OUT_SLOW=config['OUT_SLOW'],
    TECH=config['TECH'],
    EFFECT=config['EFFECT']
)

rule all: 
    input:
        # bench_bayes outfile
        expand('output/sims_{DATA}/bench/allbench_bayes_dirsim_{DATA}.RData', DATA= config['MODEL']),

        # bench_freq outfile
        expand('output/sims_{DATA}/bench/allbench_freq_dirsim_{DATA}.RData', DATA= config['MODEL']),
      
        # # extract_draws outfile
        # expand('output/sims_{DATA}/data_{DATA}.RData', DATA= config['MODEL']),
        # 
        # #sim_censusdata outfiles
        # expand('output/sims_{DATA}/simdata/dirsim_data_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # expand('output/sims_{DATA}/simdata/dirsim_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # expand('output/sims_{DATA}/outenv/simenv_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.RData', **common_params),
        # 
        # # # # run_lm outfiles
        # # expand('output/sims_{DATA}/bench/dirsim_lm_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # # expand('output/sims_{DATA}/bench/dirsim_lm_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # # 
        # # # run_dirfreq outfiles
        # # expand('output/sims_{DATA}/bench/dirsim_freqdir_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # # expand('output/sims_{DATA}/bench/dirsim_freqdir_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # # 
        # # run_ege outfiles
        # expand('output/sims_{DATA}/bench/dirsim_ege_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # expand('output/sims_{DATA}/bench/dirsim_ege_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # 
        # # run_dirbayes outfile
        # expand('output/sims_{DATA}/bench/bayesdir_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{I}-{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params, I=config['I']),

        # # # run_dir_ttest outfile
        # # expand('output/sims_{DATA}/bench/dirttest_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{I}-{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params, I=config['I']),

rule extract_draws:
    output:
        'output/sims_{DATA}/data_{DATA}.RData'
    shell:
        """
        echo "Starting extraction"
        Rscript './village_growth/sim_scripts/sim_data_dirichlet_extractfit.R' \
            --model {config[MODEL]} \
            --village {config[RDS]}
        """

rule sim_censusdata:
    input:
        rdata= 'output/sims_{DATA}/data_{DATA}.RData' 
    output:
        'output/sims_{DATA}/simdata/dirsim_data_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        'output/sims_{DATA}/simdata/dirsim_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        'output/sims_{DATA}/outenv/simenv_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.RData'
    shell:
        """
        Rscript './village_growth/sim_scripts/sim_data_dirchlet.R' \
            --rdata {input.rdata} \
            --donors {wildcards.DONORS} \
            --psg {wildcards.PSG} \
            --reps {wildcards.REPS} \
            --iter {wildcards.ITER} \
            --dg_all {wildcards.DG_ALL} \
            --dg_outslow {wildcards.DG_OUTSLOW} \
            --dg_outfast {wildcards.DG_OUTFAST} \
            --out_fast {wildcards.OUT_FAST} \
            --out_slow {wildcards.OUT_SLOW} \
            --tech {wildcards.TECH} \
            --effect {wildcards.EFFECT}
        """

rule run_dirbayes:
    input:
        data= 'output/sims_{DATA}/simdata/dirsim_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        env= 'output/sims_{DATA}/outenv/simenv_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.RData'
    output:
        'output/sims_{DATA}/bench/bayesdir_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{I}-{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
    threads: 4
    run:
        try:
            shell(f"""
                Rscript ./village_growth/sim_scripts/sim_runmod_bayesdir.R \
                    --data {input.data} \
                    --env {input.env} \
                    --iter {wildcards.I} 
            """)
        except Exception as e:
            print(f"Error processing data: {e}")
            # Optionally log the error or handle it as needed
            raise  # Re-raise the exception to signal failure

rule run_dir_ttest:
    input:
        data= 'output/sims_{DATA}/simdata/dirsim_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        env= 'output/sims_{DATA}/outenv/simenv_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.RData'
    output:
        'output/sims_{DATA}/bench/dirttest_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{I}-{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
    run:
        try:
            shell(f"""
                Rscript ./village_growth/sim_scripts/sim_runmod_bayesdir_ttest.R \
                    --data {input.data} \
                    --env {input.env} \
                    --iter {wildcards.I} 
            """)
        except Exception as e:
            print(f"Error processing data: {e}")
            # Optionally log the error or handle it as needed
            raise  # Re-raise the exception to signal failure

rule run_lm:
    input:
        data= 'output/sims_{DATA}/simdata/dirsim_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        env= 'output/sims_{DATA}/outenv/simenv_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.RData'
    output:
        'output/sims_{DATA}/bench/dirsim_lm_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        'output/sims_{DATA}/bench/dirsim_lm_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv'
    run:
        try:
            shell(f"""
            Rscript ./village_growth/sim_scripts/sim_runmod_lm.R \
                --data {input.data} \
                --env {input.env}  
            """)
        except Exception as e:
            print(f"Error processing data: {e}")
            # Optionally log the error or handle it as needed
            raise  # Re-raise the exception to signal failure

rule run_dirfreq:
    input:
        data= 'output/sims_{DATA}/simdata/dirsim_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        env= 'output/sims_{DATA}/outenv/simenv_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.RData'
    output:
        'output/sims_{DATA}/bench/dirsim_freqdir_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        'output/sims_{DATA}/bench/dirsim_freqdir_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv'
    run:
        try:
            shell(f"""
            Rscript ./village_growth/sim_scripts/sim_runmod_freqdir.R \
                --data {input.data} \
                --env {input.env}   
            """)
        except Exception as e:
            print(f"Error processing data: {e}")
            # Optionally log the error or handle it as needed
            raise  # Re-raise the exception to signal failure
rule run_ege:
    input:
        data= 'output/sims_{DATA}/simdata/dirsim_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        env= 'output/sims_{DATA}/outenv/simenv_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.RData'
    output:
        'output/sims_{DATA}/bench/dirsim_ege_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv',
        'output/sims_{DATA}/bench/dirsim_ege_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv'
    run:
        try:
            shell(f"""
            Rscript ./village_growth/sim_scripts/sim_runmod_ege.R \
                --data {input.data} \
                --env {input.env}   
            """)
        except Exception as e:
            print(f"Error processing data: {e}")
            # Optionally log the error or handle it as needed
            raise  # Re-raise the exception to signal failure
 
rule bench_freq:
    input:
        # expand('output/sims_{DATA}/bench/dirsim_lm_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # expand('output/sims_{DATA}/bench/dirsim_lm_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # expand('output/sims_{DATA}/bench/dirsim_freqdir_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        # expand('output/sims_{DATA}/bench/dirsim_freqdir_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        expand('output/sims_{DATA}/bench/dirsim_ege_models_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        expand('output/sims_{DATA}/bench/dirsim_ege_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params),
        env= 'output/sims_{DATA}/outenv/simenv_lead_d38p1t3r3_day2_lead_d50dg1_p3r3i10_o1.5z0.75_f0s0_t1_e0.RData'

        # # expand('output/sims_{DATA}/bench/dirttest_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{I}-{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params, I=config['I'])
    output:
        'output/sims_{DATA}/bench/allbench_freq_dirsim_{DATA}.RData'
    shell:
        """
        Rscript ./village_growth/sim_scripts/sim_bench_freqmods.R \
            --outdir ./output/sims_{wildcards.DATA}/bench/ \
            --model {wildcards.DATA} \
            --env {input.env}
        """

rule bench_bayes:
    input:
        expand('output/sims_{DATA}/bench/bayesdir_results_{DATA}_d{DONORS}dg{DG_ALL}_p{PSG}r{REPS}i{I}-{ITER}_o{DG_OUTFAST}z{DG_OUTSLOW}_f{OUT_FAST}s{OUT_SLOW}_t{TECH}_e{EFFECT}.csv', **common_params, I=config['I']),
        env= 'output/sims_{DATA}/outenv/simenv_lead_d38p1t3r3_day2_lead_d50dg1_p3r3i10_o1.5z0.75_f0s0_t1_e0.RData'
    output:
        'output/sims_{DATA}/bench/allbench_bayes_dirsim_{DATA}.RData'
    shell:
        """
        Rscript ./village_growth/sim_scripts/sim_bench_bayesdir.R \
            --outdir ./output/sims_{wildcards.DATA}/bench/ \
            --model {wildcards.DATA} \
            --env {input.env}
        """
