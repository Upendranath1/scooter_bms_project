from bms import protect, balance
ok = [3.7]*13
assert protect(ok, 10, 25) == []
assert protect(ok[:-1]+[4.30], 0, 25) == ["OVERVOLTAGE"]
assert protect(ok[:-1]+[2.70], 0, 25) == ["UNDERVOLTAGE"]
assert protect(ok, 70, 25) == ["OVERCURRENT"]
assert protect(ok, 10, 65) == ["TEMPERATURE"]
assert protect(ok, -5, -2) == ["TEMPERATURE"]   # charging below 0 C
assert balance(ok[:-1]+[3.75]) == [12]
print("All 7 tests passed")
