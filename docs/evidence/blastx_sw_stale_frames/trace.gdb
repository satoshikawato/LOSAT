set pagination off
set confirm off
set print thread-events off
set print inferior-events off
break *Blast_RedoOneMatchSmithWaterman
commands
silent
set $n = 0
set $a = (long)$rdx
while $a != 0
  set $n = $n + 1
  set $a = *(long*)($a + 40)
end
printf "SWTRACE enter hspcnt=%d listlen=%d list=0x%lx ctx=%d oid=%d\n", (int)$rcx, $n, (long)$rdx, *(int*)((long)$rdx + 8), *(int*)((long)$r8 + 4)
continue
end
break *0xFF9243
commands
silent
printf "SWTRACE ret status=%d\n", (int)$eax
continue
end
run
quit
