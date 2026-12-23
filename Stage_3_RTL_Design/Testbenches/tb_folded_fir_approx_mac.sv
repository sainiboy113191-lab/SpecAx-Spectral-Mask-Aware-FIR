`timescale 1ns/1ps

module tb_folded_fir_approx_mac;

    // =====================================
    // SIGNALS
    // =====================================

    logic clk = 0;

    logic rst_n;

    logic in_valid;

    logic signed [11:0] x_in;

    logic out_valid;

    logic signed [11:0] y_out;


    // =====================================
    // PARAMETERS
    // =====================================

    localparam int N_SAMPLES = 2000;


    // =====================================
    // INPUT MEMORY
    // =====================================

    logic signed [11:0] stim_mem [0:N_SAMPLES-1];

    integer fd_out;

    integer i;


    // =====================================
    // DUT
    // =====================================

    folded_fir_approx_mac #(

        .COEFF_MEM_FILE("coeffs_predist_q15.mem"),

        .TRUNC_MEM_FILE("trunc_levels.mem")

    ) dut (

        .clk(clk),

        .rst_n(rst_n),

        .in_valid(in_valid),

        .x_in(x_in),

        .out_valid(out_valid),

        .y_out(y_out)

    );


    // =====================================
    // CLOCK GENERATION
    // =====================================

    always #5 clk = ~clk;


    // =====================================
    // OUTPUT MONITOR
    // =====================================

    initial begin

        fd_out = $fopen("rtl_out.txt", "w");

        if (fd_out == 0) begin

            $display("ERROR: Cannot create rtl_out.txt");

            $finish;

        end

    end


    always @(posedge clk) begin

        if (out_valid) begin

            $fwrite(fd_out, "%0d\n", y_out);

        end

    end


    // =====================================
    // MAIN TEST
    // =====================================

    initial begin

        $display("--------------------------------");

        $display("STAGE 3 FIR RTL SIMULATION");

        $display("--------------------------------");


        // Load ECG input

        $readmemh(
            "../Stage_1_Golden_Model/ecg_mitbih_in.hex",
            stim_mem
        );


        rst_n = 0;

        in_valid = 0;

        x_in = 0;


        // Reset

        repeat (5) @(negedge clk);

        rst_n = 1;


        // Apply input samples

        for (i = 0; i < N_SAMPLES; i = i + 1) begin

            @(negedge clk);

            in_valid = 1;

            x_in = stim_mem[i];

        end


        // Stop input

        @(negedge clk);

        in_valid = 0;

        x_in = 0;


        // Wait for final output

        repeat (5) @(negedge clk);


        $fclose(fd_out);


        $display("--------------------------------");

        $display("SIMULATION COMPLETED");

        $display("RTL output saved in rtl_out.txt");

        $display("--------------------------------");


        $finish;

    end

endmodule