- TBLASTX with `-subject` needs less memory at its peak when large genomes are compared with many threads. The numbers
  that the linking of HSPs needs for one group now lie in one block. On 64-bit Linux with glibc the block of a large group
  goes back to the system when the group is done; before, the freed arrays of earlier groups stayed with each thread. The
  output is unchanged.
