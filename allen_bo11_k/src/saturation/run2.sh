cd /home/user/work
D=/home/user/data
URL=https://allen-brain-observatory.s3.us-west-2.amazonaws.com/visual-coding-neuropixels/ecephys-cache
( curl -sS -o $D/session_750749662.nwb $URL/session_750749662/session_750749662.nwb && echo done 750749662 >> $D/dl_more.log ) &
for s in 751348571 755434585 756029989 750749662; do
  while ! grep -q "done $s" $D/dl_more.log 2>/dev/null; do sleep 10; done
  L=$(curl -sI $URL/session_$s/session_$s.nwb | grep -i content-length | tr -dc 0-9)
  truncate -s $L $D/session_$s.nwb
  python3 -I load_allen.py $D/session_$s.nwb units.csv channels.csv dg_$s.npz > load_$s.log 2>&1
  python3 -I saturation.py dg_$s.npz sat_$s.json > sat_$s.log 2>&1
  rm -f $D/session_$s.nwb
done
echo ALLDONE > run_sessions.done
