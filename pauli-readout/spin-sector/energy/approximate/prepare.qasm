OPENQASM 2.0;
include "qelib1.inc";
qreg q[12];

// Four logical qubits form a path. Local Clifford gates give the required phases.
h q[0];
h q[1];
h q[6];
h q[7];
cz q[1],q[0];
cz q[0],q[6];
cz q[6],q[7];
h q[6];
s q[6];
h q[6];
sdg q[0];
h q[0];
s q[0];
h q[0];
sdg q[1];
z q[6];
sdg q[7];

// Encode the four occupation choices in the eight active modes.
cx q[0],q[5];
cx q[1],q[2];
cx q[6],q[8];
cx q[7],q[11];
x q[0];
x q[1];
x q[6];
x q[7];

// Append z q[0]; and z q[6]; to prepare the second state.
