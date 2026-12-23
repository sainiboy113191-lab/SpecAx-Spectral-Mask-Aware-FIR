
`timescale 1ns/1ps

module tb_stage3_impulse;

    logic clk = 0;
    logic rst_n = 0;
    logic in_valid = 0;
    logic signed [11:0] x_in = 0;

    logic out_valid;
    logic signed [11:0] y_out;

    integer fd;
    integer i;
    integer sample_count = 0;

    folded_fir_approx_mac dut (
        .clk(clk),
        .rst_n(rst_n),
        .in_valid(in_valid),
        .x_in(x_in),
        .out_valid(out_valid),
        .y_out(y_out)
    );

    always #5 clk = ~clk;

    // Capture RTL output samples
    always @(posedge clk) begin

        if (rst_n && out_valid) begin

            $display("OUTPUT: y_out = %0d at time %0t",
                     y_out, $time);

            $fwrite(fd, "%0d\n", y_out);

            sample_count = sample_count + 1;

        end

    end

    initial begin

        $display("=================================");
        $display("STAGE 3 IMPULSE RESPONSE TEST");
        $display("=================================");

        fd = $fopen("rtl_impulse_out.txt", "w");

        $display("DEBUG: File opened, fd = %0d", fd);

        if (fd == 0) begin
            $display("ERROR: Cannot open output file");
            $finish;
        end

        rst_n = 0;
        in_valid = 0;
        x_in = 0;

        repeat (5) @(negedge clk);

        rst_n = 1;

        $display("DEBUG: Reset released");

        // Apply one impulse
        @(negedge clk);

        in_valid = 1;
        x_in = 12'sd256;

        $display("DEBUG: Impulse applied = 256");

        // Apply zero samples after impulse
        for (i = 0; i < 120; i = i + 1) begin

            @(negedge clk);

            in_valid = 1;
            x_in = 0;

        end

        // Stop input
        @(negedge clk);

        in_valid = 0;
        x_in = 0;

        // Allow final outputs to settle
        repeat (5) @(negedge clk);

        $fclose(fd);

        $display("=================================");
        $display("Impulse response simulation done");
        $display("Total output samples = %0d", sample_count);
        $display("Output file = rtl_impulse_out.txt");
        $display("=================================");

        $finish;

    end

endmodule
